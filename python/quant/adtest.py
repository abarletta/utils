"""Anderson-Darling goodness-of-fit test.

A port of MATLAB's ``adtest`` (Statistics and Machine Learning Toolbox,
R2025b).  The numerics follow the MATLAB implementation operation by
operation, including the helper routines it relies on (``fzero``, ``evfit``,
``prctile``, ``normcdf``, ``expcdf``, ``evcdf``), so results agree with MATLAB
to floating-point round-off.

Two kinds of test are supported:

* **Simple hypothesis** -- ``distribution`` is a fully specified distribution
  (any object with a ``cdf`` method, e.g. a frozen ``scipy.stats``
  distribution, or a plain CDF callable).  P-values come from Marsaglia &
  Marsaglia's finite-sample approximation, from the limiting distribution
  (``asymptotic=True``) or from Monte-Carlo simulation (``mctol``).
* **Composite hypothesis** -- ``distribution`` is the name of a family
  (``"normal"``, ``"exponential"``, ``"ev"``/``"extreme value"``,
  ``"lognormal"``, ``"weibull"``) whose parameters are estimated from the
  data.  P-values come from tabulated critical values or from Monte-Carlo
  simulation (``mctol``).

References
----------
D'Agostino and Stephens, *Goodness-Of-Fit Techniques*, Marcel-Dekker, 1986.
Marsaglia, G. and Marsaglia, J. C. W. (2004), "Evaluating the Anderson-Darling
distribution", *Journal of Statistical Software*, 9(2).
Stephens, M. A. (1974), "EDF Statistics for Goodness of Fit and Some
Comparisons", *Journal of the American Statistical Association*.
Pettitt, A. N. (1977), "Testing the Normality of Several Independent Samples
Using the Anderson-Darling Statistic", *JRSS Series C*, 26(2).

Differences from MATLAB
-----------------------
Python has no ``nargout``, so all four outputs are always computed.  This
changes behaviour in the two situations where MATLAB fails only because the
critical value was requested:

* Simple test with ``alpha`` outside the tabulated range [0.0005, 0.99] and
  no ``mctol``: MATLAB raises ``stats:adtest:BadAlpha2`` when CV is requested.
  Here ``critical_value`` is NaN and an :class:`ADTestWarning` is issued;
  ``h``, ``pvalue`` and ``statistic`` are as in MATLAB.
* Simple asymptotic test with ``alpha == 0.99``: MATLAB's search for the
  starting point fails (``MATLAB:fzero:LengthArg2``).  Here the root search
  starts at the tabulated value for 0.99 and returns the critical value.

The finite-sample critical-value table (simple test) is reproduced verbatim,
including MATLAB's ordering of the n=32 and n=48 rows, which are stored in
the opposite order to the sample sizes they are interpolated against.  The
critical values for 24 < n < 64 therefore match MATLAB, not the intended
table.
"""

from __future__ import annotations

import math
import warnings
from typing import Any, Callable, NamedTuple, Union

import numpy as np
from numpy.typing import ArrayLike
from scipy.interpolate import PchipInterpolator
from scipy.special import erfc

__all__ = ["adtest", "ADTestResult", "ADTestWarning"]


class ADTestWarning(UserWarning):
    """Warning issued by :func:`adtest` (mirrors MATLAB's ``stats:adtest:*`` warnings)."""


class ADTestResult(NamedTuple):
    """Result of :func:`adtest`, in MATLAB's output order ``[H, pVal, ADStat, CV]``."""

    h: bool
    """True if the null hypothesis is rejected at significance level ``alpha``."""
    pvalue: float
    """P-value of the test."""
    statistic: float
    """Anderson-Darling test statistic."""
    critical_value: float
    """Critical value of the test at significance level ``alpha``."""


# A CDF callable or an object exposing ``cdf`` (e.g. a frozen scipy.stats distribution).
Distribution = Union[str, Callable[[np.ndarray], ArrayLike], Any]

# Message text from MATLAB's resources/stats/en/adtest.xml, keyed by message ID.
_MESSAGES = {
    "BadAsymptoticWithProbDist": "The asymptotic Anderson-Darling test is not valid when "
    "testing for a distribution family.",
    "BadAsymptoticWithMCTol": "The asymptotic Anderson-Darling test cannot be used when "
    "running simulations.",
    "BadXSample": "Sample data X must be a real vector.",
    "BadAlpha": "Significance level ALPHA must be a scalar between 0 and 1.",
    "BadAlpha2": "Significance level ALPHA is outside range of lookup table. Use a value in "
    "the interval [{0}, {1}], or use the MCTOL input argument.",
    "BadAlpha3": "Significance level ALPHA is outside range of lookup table. You may get more "
    "accurate results using the MCTOL input argument. The critical value output may be "
    "inaccurate.",
    "BadMCTol": "Monte-Carlo standard error tolerance MCTOL must be a positive scalar value.",
    "BadDistribution": "Hypothesized distribution name must be the name of a supported "
    "distribution.",
    "AsymptoticWithSmallN": "For sample size {0}, the asymptotic distribution will be not be "
    "as accurate. Use the default non-asymptotic case for finite sample size instead.",
    "SmallSampleSize": "You may get a P-value that will not be accurate to within 4 digits "
    "of precision over the entire distribution range.",
    "NotEnoughData": "Not enough data for the composite test: you must enter at least 4 "
    "sample points.",
    "BadDataForDistribution": "Data is not compatible with this distribution test. Setting "
    "p-value to zero.",
    "OutOfRangePHigh": "P is greater than the largest tabulated value, returning {0}.",
    "OutOfRangePLow": "P is less than the smallest tabulated value, returning {0}.",
    "BadAndersonDarlingStatistic": "Invalid value for Anderson-Darling statistic.",
    "BadValuesForErrorFunction": "Error function only defined between 0 and 1.",
    "BadXForAsymptoticDistribution": "Distribution is invalid for negative values.",
}


def _msg(key: str, *args: Any) -> str:
    return _MESSAGES[key].format(*args)


def _warn(key: str, *args: Any) -> None:
    # _warn -> _simple_test/_composite_test -> adtest -> caller
    warnings.warn(_msg(key, *args), ADTestWarning, stacklevel=4)


# --------------------------------------------------------------------------
# Tables
# --------------------------------------------------------------------------

_ALPHAS = np.array([0.0005, 0.001, 0.0015, 0.002, 0.005, 0.01, 0.025, 0.05, 0.1, 0.15,
                    0.2, 0.25, 0.3, 0.35, 0.4, 0.45, 0.5, 0.55, 0.6, 0.65, 0.7, 0.75,
                    0.8, 0.85, 0.9, 0.95, 0.99])
_LOG_ALPHAS = np.log(_ALPHAS)

# Composite normal: A_n = a + b/n + c/n^2 (improved Pettitt method).
_NORM_A = np.array([1.5649, 1.4407, 1.3699, 1.3187, 1.1556, 1.0339, 0.8733, 0.7519, 0.6308,
                    0.5598, 0.5092, 0.4694, 0.4366, 0.4084, 0.3835, 0.3611, 0.3405, 0.3212,
                    0.3029, 0.2852, 0.2679, 0.2506, 0.2330, 0.2144, 0.1935, 0.1673, 0.1296])
_NORM_B = np.array([-0.9362, -0.9029, -0.8906, -0.8865, -0.8375, -0.7835, -0.6746, -0.5835,
                    -0.4775, -0.4094, -0.3679, -0.3327, -0.3099, -0.2969, -0.2795, -0.2623,
                    -0.2464, -0.2325, -0.2164, -0.1994, -0.1784, -0.1569, -0.1377, -0.1201,
                    -0.0989, -0.0800, -0.0598])
_NORM_C = np.array([-8.3249, -6.6022, -5.6461, -4.9685, -3.2208, -2.1647, -1.2460, -0.7803,
                    -0.4627, -0.3672, -0.2833, -0.2349, -0.1442, -0.0229, 0.0377, 0.0817,
                    0.1150, 0.1583, 0.1801, 0.1887, 0.1695, 0.1513, 0.1533, 0.1724, 0.2027,
                    0.3158, 0.6431])

# Composite exponential: A_n = a + b/n.
_EXP_A = np.array([3.2371, 2.9303, 2.7541, 2.6307, 2.2454, 1.9621, 1.5928, 1.3223, 1.0621,
                   0.9153, 0.8134, 0.7355, 0.6725, 0.6194, 0.5734, 0.5326, 0.4957, 0.4617,
                   0.4301, 0.4001, 0.3712, 0.3428, 0.3144, 0.2849, 0.2527, 0.2131, 0.1581])
_EXP_B = np.array([1.6146, 0.8716, 0.4715, 0.2066, -0.4682, -0.7691, -0.7388, -0.5758,
                   -0.4036, -0.3142, -0.2564, -0.2152, -0.1845, -0.1607, -0.1409, -0.1239,
                   -0.1084, -0.0942, -0.0807, -0.0674, -0.0537, -0.0401, -0.0261, -0.0116,
                   0.0047, 0.0275, 0.0780])

# Composite extreme value: A_n = a + b/sqrt(n).
_EV_A = np.array([1.6473, 1.5095, 1.4301, 1.3742, 1.1974, 1.0667, 0.8961, 0.7683, 0.6416,
                  0.5680, 0.5156, 0.4744, 0.4405, 0.4115, 0.3858, 0.3626, 0.3415, 0.3217,
                  0.3029, 0.2848, 0.2672, 0.2496, 0.2315, 0.2124, 0.1909, 0.1633, 0.1223])
_EV_B = np.array([-0.7097, -0.5934, -0.5328, -0.4930, -0.3708, -0.2973, -0.2075, -0.1449,
                  -0.0892, -0.0619, -0.0442, -0.0302, -0.0196, -0.0112, -0.0039, 0.0024,
                  0.0074, 0.0122, 0.0167, 0.0207, 0.0245, 0.0282, 0.0323, 0.0371, 0.0436,
                  0.0549, 0.0813])

# Simple test, finite-sample critical values: rows = sample sizes, columns = _ALPHAS.
# NOTE: rows 12 and 13 hold the n=48 and n=32 values respectively, while
# _SAMPLE_SIZES lists 32 before 48.  This reproduces MATLAB (see module docstring).
_SAMPLE_SIZES = np.array([1, 2, 3, 4, 5, 6, 7, 8, 12, 16, 24, 32, 48, 64, 88, 100, 128, 256,
                          np.inf])
_FINITE_CVS = np.array([
    [7.2943, 6.6014, 6.1962, 5.9088, 4.9940, 4.3033, 3.3946, 2.7142, 2.0470, 1.6682, 1.4079, 1.2130, 1.0596, 0.9353, 0.8326, 0.7465, 0.6740, 0.6126, 0.5606, 0.5170, 0.4806, 0.4508, 0.4271, 0.4091, np.nan, np.nan, np.nan],  # n=1
    [7.6624, 6.4955, 5.9916, 5.6682, 4.7338, 4.0740, 3.2247, 2.5920, 1.9774, 1.6368, 1.4078, 1.2329, 1.0974, 0.9873, 0.8947, 0.8150, 0.7448, 0.6820, 0.6251, 0.5727, 0.5240, 0.4779, 0.4337, 0.3903, 0.3462, 0.3030, 0.2558],  # n=2
    [7.2278, 6.3094, 5.8569, 5.5557, 4.6578, 4.0111, 3.1763, 2.5581, 1.9620, 1.6314, 1.4079, 1.2390, 1.1065, 0.9979, 0.9060, 0.8264, 0.7560, 0.6928, 0.6350, 0.5816, 0.5314, 0.4835, 0.4371, 0.3907, 0.3424, 0.2885, 0.2255],  # n=3
    [7.0518, 6.2208, 5.7904, 5.4993, 4.6187, 3.9788, 3.1518, 2.5414, 1.9545, 1.6288, 1.4080, 1.2416, 1.1104, 1.0025, 0.9110, 0.8315, 0.7611, 0.6977, 0.6397, 0.5859, 0.5352, 0.4868, 0.4395, 0.3920, 0.3421, 0.2845, 0.2146],  # n=4
    [6.9550, 6.1688, 5.7507, 5.4653, 4.5949, 3.9591, 3.1370, 2.5314, 1.9501, 1.6272, 1.4080, 1.2430, 1.1126, 1.0051, 0.9138, 0.8344, 0.7640, 0.7005, 0.6424, 0.5884, 0.5375, 0.4888, 0.4411, 0.3930, 0.3424, 0.2833, 0.2097],  # n=5
    [6.8935, 6.1345, 5.7242, 5.4426, 4.5789, 3.9459, 3.1271, 2.5248, 1.9472, 1.6262, 1.4081, 1.2439, 1.1140, 1.0067, 0.9156, 0.8362, 0.7658, 0.7023, 0.6441, 0.5901, 0.5391, 0.4901, 0.4422, 0.3938, 0.3427, 0.2828, 0.2071],  # n=6
    [6.8509, 6.1102, 5.7053, 5.4264, 4.5674, 3.9364, 3.1201, 2.5201, 1.9451, 1.6255, 1.4081, 1.2445, 1.1149, 1.0079, 0.9168, 0.8375, 0.7671, 0.7036, 0.6454, 0.5912, 0.5401, 0.4911, 0.4430, 0.3944, 0.3430, 0.2826, 0.2056],  # n=7
    [6.8196, 6.0920, 5.6912, 5.4142, 4.5588, 3.9293, 3.1148, 2.5166, 1.9436, 1.6249, 1.4081, 1.2450, 1.1156, 1.0087, 0.9177, 0.8384, 0.7681, 0.7045, 0.6463, 0.5921, 0.5409, 0.4918, 0.4436, 0.3949, 0.3433, 0.2825, 0.2046],  # n=8
    [6.7486, 6.0500, 5.6582, 5.3856, 4.5384, 3.9124, 3.1024, 2.5084, 1.9400, 1.6237, 1.4081, 1.2460, 1.1171, 1.0106, 0.9197, 0.8406, 0.7702, 0.7066, 0.6483, 0.5941, 0.5428, 0.4935, 0.4451, 0.3961, 0.3441, 0.2826, 0.2029],  # n=12
    [6.7140, 6.0292, 5.6417, 5.3713, 4.5281, 3.9040, 3.0962, 2.5044, 1.9382, 1.6230, 1.4081, 1.2465, 1.1179, 1.0115, 0.9207, 0.8416, 0.7712, 0.7077, 0.6493, 0.5950, 0.5437, 0.4944, 0.4459, 0.3968, 0.3445, 0.2827, 0.2023],  # n=16
    [6.6801, 6.0084, 5.6252, 5.3569, 4.5178, 3.8955, 3.0900, 2.5003, 1.9365, 1.6224, 1.4081, 1.2470, 1.1186, 1.0123, 0.9217, 0.8426, 0.7723, 0.7087, 0.6503, 0.5960, 0.5446, 0.4952, 0.4466, 0.3974, 0.3450, 0.2829, 0.2019],  # n=24
    [6.6468, 5.9877, 5.6087, 5.3425, 4.5075, 3.8869, 3.0837, 2.4963, 1.9347, 1.6218, 1.4082, 1.2474, 1.1193, 1.0132, 0.9226, 0.8436, 0.7732, 0.7097, 0.6513, 0.5969, 0.5455, 0.4960, 0.4474, 0.3980, 0.3455, 0.2832, 0.2016],  # n=48 (used for n=32)
    [6.6634, 5.9980, 5.6169, 5.3497, 4.5127, 3.8912, 3.0868, 2.4983, 1.9356, 1.6221, 1.4081, 1.2472, 1.1190, 1.0128, 0.9222, 0.8431, 0.7728, 0.7092, 0.6508, 0.5965, 0.5451, 0.4956, 0.4470, 0.3977, 0.3453, 0.2830, 0.2017],  # n=32 (used for n=48)
    [6.6385, 5.9825, 5.6046, 5.3389, 4.5049, 3.8848, 3.0822, 2.4953, 1.9343, 1.6217, 1.4082, 1.2475, 1.1195, 1.0134, 0.9228, 0.8438, 0.7735, 0.7099, 0.6516, 0.5972, 0.5458, 0.4962, 0.4476, 0.3982, 0.3456, 0.2833, 0.2016],  # n=64
    [6.6318, 5.9783, 5.6012, 5.3360, 4.5028, 3.8830, 3.0809, 2.4944, 1.9339, 1.6215, 1.4082, 1.2476, 1.1197, 1.0136, 0.9230, 0.8440, 0.7737, 0.7101, 0.6517, 0.5974, 0.5459, 0.4964, 0.4477, 0.3984, 0.3457, 0.2833, 0.2015],  # n=88
    [6.6297, 5.9770, 5.6001, 5.3350, 4.5021, 3.8825, 3.0805, 2.4942, 1.9338, 1.6215, 1.4082, 1.2476, 1.1197, 1.0136, 0.9231, 0.8441, 0.7738, 0.7102, 0.6518, 0.5974, 0.5460, 0.4965, 0.4478, 0.3984, 0.3458, 0.2834, 0.2015],  # n=100
    [6.6262, 5.9748, 5.5984, 5.3335, 4.5010, 3.8816, 3.0798, 2.4937, 1.9336, 1.6214, 1.4082, 1.2477, 1.1198, 1.0137, 0.9232, 0.8442, 0.7739, 0.7103, 0.6519, 0.5975, 0.5461, 0.4966, 0.4479, 0.3985, 0.3458, 0.2834, 0.2015],  # n=128
    [6.6201, 5.9709, 5.5953, 5.3308, 4.4990, 3.8800, 3.0787, 2.4930, 1.9333, 1.6213, 1.4082, 1.2478, 1.1199, 1.0139, 0.9234, 0.8443, 0.7740, 0.7105, 0.6521, 0.5977, 0.5463, 0.4967, 0.4480, 0.3986, 0.3459, 0.2834, 0.2015],  # n=256
    [6.6127, 5.9694, 5.5955, 5.3314, 4.4982, 3.87813, 3.0775, 2.4924, 1.9330, 1.6212, 1.4082, 1.2479, 1.1201, 1.0140, 0.9235, 0.8445, 0.7742, 0.7106, 0.6523, 0.5979, 0.5464, 0.4969, 0.4481, 0.3987, 0.3460, 0.2835, 0.2015],  # n=Inf
])

# Simple test, asymptotic critical values (starting points for the root search).
_ASYMPTOTIC_CVS = np.array([
    6.6127034546551, 5.9694013422151, 5.5954643397078, 5.3313658857909, 4.4981996466091,
    3.8781250216054, 3.0774641787107, 2.4923671600494, 1.9329578327416, 1.6212385363175,
    1.4081977005506, 1.2478596347253, 1.1200136586965, 1.0140004020016, 0.9235137094902,
    0.8445069178452, 0.7742142410993, 0.7106405935247, 0.6522701010084, 0.5978828157471,
    0.5464229310982, 0.4968804113119, 0.4481425895777, 0.3987228486242, 0.3460480234939,
    0.2835161264344, 0.2014922164166])

_FAMILIES = ("normal", "exponential", "ev", "lognormal", "weibull", "extreme value")

_REALMIN = np.finfo(float).tiny
_REALMAX = np.finfo(float).max
_EPS = np.finfo(float).eps


# --------------------------------------------------------------------------
# Public API
# --------------------------------------------------------------------------

def adtest(
    x: ArrayLike,
    distribution: Distribution = "normal",
    *,
    alpha: float = 0.05,
    mctol: float | None = None,
    asymptotic: bool = False,
    rng: int | np.random.Generator | np.random.RandomState | None = None,
) -> ADTestResult:
    """Anderson-Darling goodness-of-fit hypothesis test.

    Tests the null hypothesis that the sample ``x`` comes from
    ``distribution``.  NaN values in ``x`` are ignored.

    Parameters
    ----------
    x : array_like
        Sample data: a real vector (1-D, or 2-D with a single row or column).
    distribution : str, distribution object or callable, default ``"normal"``
        * A family name for a *composite* test with parameters estimated
          from ``x``: ``"normal"``, ``"exponential"``, ``"ev"`` (or
          ``"extreme value"``, type I minimum extreme value), ``"lognormal"``
          or ``"weibull"``.  Names are case-insensitive and may be abbreviated
          to any unambiguous prefix (``"norm"``, ``"exp"``, ``"logn"``,
          ``"weib"``, ...).
        * A fully specified distribution for a *simple* test: any object with
          a ``cdf`` method (e.g. ``scipy.stats.norm(0, 1)``) or a callable
          returning the CDF evaluated at an array of points.
    alpha : float, default 0.05
        Significance level, strictly between 0 and 1.
    mctol : float, optional
        If given, compute the p-value and critical value by Monte-Carlo
        simulation, with enough replications that the standard error of the
        p-value is below ``mctol``.
    asymptotic : bool, default False
        Use the limiting distribution of the statistic.  Only valid for a
        simple test without ``mctol``; recommended for n > 120.
    rng : int, numpy Generator or RandomState, optional
        Random source for the Monte-Carlo simulation.  An int or None is
        passed to :func:`numpy.random.default_rng`.  A
        ``numpy.random.RandomState(seed)`` draws the same uniforms as
        MATLAB's ``rng(seed, 'twister')``, which reproduces MATLAB's
        Monte-Carlo results for the simple, exponential and extreme value
        (and Weibull) tests; MATLAB's normal draws cannot be reproduced.

    Returns
    -------
    ADTestResult
        Named tuple ``(h, pvalue, statistic, critical_value)``.  ``h`` is True
        when the null hypothesis is rejected at level ``alpha``.

    Raises
    ------
    ValueError
        For invalid arguments, or fewer than 4 data points in a composite test.

    Warns
    -----
    ADTestWarning
        When the p-value is clipped to the tabulated range, the sample is too
        small for the requested approximation, ``alpha`` lies outside the
        tabulated range, or the data are incompatible with the distribution.

    Examples
    --------
    >>> import numpy as np
    >>> from scipy import stats
    >>> x = np.random.default_rng(0).standard_normal(50)
    >>> h, p, stat, cv = adtest(x)                          # composite normal
    >>> res = adtest(x, stats.norm(0, 1), asymptotic=True)  # simple, limiting distribution
    >>> res = adtest(np.exp(x), "logn", mctol=0.01, rng=1)  # Monte-Carlo p-value
    """
    is_dist_object = not isinstance(distribution, str) and (
        hasattr(distribution, "cdf") or callable(distribution))

    if asymptotic and not is_dist_object:
        raise ValueError(_msg("BadAsymptoticWithProbDist"))
    if asymptotic and mctol is not None:
        raise ValueError(_msg("BadAsymptoticWithMCTol"))

    x = _as_real_vector(x)
    x = x[~np.isnan(x)]
    n = x.size

    alpha = _as_scalar(alpha)
    if alpha is None or not (0 < alpha < 1):
        raise ValueError(_msg("BadAlpha"))

    if mctol is not None:
        mctol = _as_scalar(mctol)
        if mctol is None or not mctol > 0:
            raise ValueError(_msg("BadMCTol"))

    if isinstance(distribution, str):
        family = _match_family(distribution)
        return _composite_test(x, n, family, alpha, mctol, rng)
    if is_dist_object:
        cdf = distribution.cdf if hasattr(distribution, "cdf") else distribution
        return _simple_test(x, n, cdf, alpha, mctol, asymptotic, rng)
    raise ValueError(_msg("BadDistribution"))


# --------------------------------------------------------------------------
# Argument handling
# --------------------------------------------------------------------------

def _as_real_vector(x: ArrayLike) -> np.ndarray:
    arr = np.asarray(x)
    if np.iscomplexobj(arr):
        raise ValueError(_msg("BadXSample"))
    is_vector = arr.ndim <= 1 or (arr.ndim == 2 and 1 in arr.shape)
    if not is_vector:
        raise ValueError(_msg("BadXSample"))
    try:
        return arr.astype(float).ravel()
    except (TypeError, ValueError):
        raise ValueError(_msg("BadXSample")) from None


def _as_scalar(value: Any) -> float | None:
    """Return ``value`` as a float if it is a real numeric scalar, else None."""
    arr = np.asarray(value)
    if arr.size != 1 or np.iscomplexobj(arr) or arr.dtype.kind not in "biuf":
        return None
    return float(arr.item())


def _match_family(name: str) -> str:
    """Case-insensitive, unambiguous-prefix match, as MATLAB's getParamVal."""
    lowered = name.lower()
    matches = [f for f in _FAMILIES if lowered and f.startswith(lowered)]
    if len(matches) > 1:
        exact = [f for f in matches if f == lowered]
        if len(exact) != 1:
            raise ValueError(
                f"The value '{name}' is a partial match for more than one valid value for "
                "the distribution name argument.")
        matches = exact
    if not matches:
        raise ValueError(
            f"The value '{name}' is not a valid choice for the distribution name argument. "
            f"Valid choices are: {', '.join(repr(f) for f in _FAMILIES)}.")
    return matches[0]


# --------------------------------------------------------------------------
# Simple hypothesis (fully specified distribution)
# --------------------------------------------------------------------------

def _simple_test(x, n, cdf, alpha, mctol, asymptotic, rng) -> ADTestResult:
    z = np.asarray(cdf(x), dtype=float).reshape(n)
    stat = _ad_statistic(z)

    if mctol is None:
        if asymptotic:
            if n <= 120:
                _warn("AsymptoticWithSmallN", n)
            pvalue = 1.0 - _ad_inf(stat)
        elif n == 1:
            # Exact formula for n = 1, valid for stat >= log(4) - 1 (always the case).
            pvalue = 1.0 - math.sqrt(max(1.0 - 4.0 * math.exp(-1.0 - stat), 0.0))
        else:
            if n < 4:
                _warn("SmallSampleSize")
            # Marsaglia & Marsaglia: Pr(A_n >= stat) = 1 - Pr(A_n < stat).
            pvalue = 1.0 - _ad_n(n, stat)
        crit = _simple_critical_value(n, alpha, asymptotic)
    else:
        crit, pvalue = _adtest_mc(stat, n, alpha, "uniform", mctol, rng)

    return ADTestResult(bool(pvalue < alpha), float(pvalue), float(stat), float(crit))


def _simple_critical_value(n: int, alpha: float, asymptotic: bool) -> float:
    if alpha < _ALPHAS[0] or alpha > _ALPHAS[-1]:
        # MATLAB raises BadAlpha2 here, but only when CV is requested.
        warnings.warn(
            _msg("BadAlpha2", f"{_ALPHAS[0]:g}", f"{_ALPHAS[-1]:g}")
            + " The critical value is set to NaN.", ADTestWarning, stacklevel=4)
        return math.nan
    if asymptotic:
        above = np.flatnonzero(_ALPHAS > alpha)
        # MATLAB fails for alpha == 0.99 (no tabulated alpha above it); start
        # from the last tabulated value instead.
        start = _ASYMPTOTIC_CVS[above[0] - 1] if above.size else _ASYMPTOTIC_CVS[-1]
        crit, _ = _fzero(lambda ad: 1.0 - _ad_inf(ad) - alpha, start)
        return crit
    return _interp_finite_cv(n, alpha)


def _interp_finite_cv(n: int, alpha: float) -> float:
    """Bilinear interpolation in (1/n, log(alpha)), as MATLAB's interp2.

    Corners with zero weight are skipped so that NaN table entries do not
    contaminate queries lying exactly on a grid line (MATLAB behaviour).
    """
    if n == 0:  # 1/n = Inf lies outside the grid: MATLAB's interp2 returns NaN
        return math.nan
    xs = (1.0 / _SAMPLE_SIZES)[::-1]      # ascending: 0, 1/256, ..., 1
    table = _FINITE_CVS[::-1]              # rows in the same order as xs

    def bracket(grid, q):
        i = int(np.clip(np.searchsorted(grid, q, side="right") - 1, 0, grid.size - 2))
        return i, (q - grid[i]) / (grid[i + 1] - grid[i])

    def lerp(v0, v1, t):
        if t == 0.0:
            return v0
        if t == 1.0:
            return v1
        return (1.0 - t) * v0 + t * v1

    ix, tx = bracket(xs, 1.0 / n)
    iy, ty = bracket(_LOG_ALPHAS, math.log(alpha))
    col = lambda i: lerp(table[i, iy], table[i, iy + 1], ty)  # noqa: E731
    if tx == 0.0:
        return float(col(ix))
    if tx == 1.0:
        return float(col(ix + 1))
    return float(lerp(col(ix), col(ix + 1), tx))


# --------------------------------------------------------------------------
# Composite hypothesis (parameters estimated from the data)
# --------------------------------------------------------------------------

def _composite_test(x, n, family, alpha, mctol, rng) -> ADTestResult:
    if n < 4:
        raise ValueError(_msg("NotEnoughData"))

    # MATLAB's log() of negative data returns complex values, which the
    # normal / extreme value branches reject.
    complex_data = False
    if family in ("lognormal", "weibull"):
        complex_data = bool(np.any(x < 0))
        with np.errstate(divide="ignore", invalid="ignore"):
            x = np.log(x)
        family = "normal" if family == "lognormal" else "ev"

    with np.errstate(divide="ignore", invalid="ignore"):
        if family == "normal":
            if complex_data:
                _warn("BadDataForDistribution")
                stat = math.nan
            else:
                stat = _ad_statistic(_normcdf(x, np.mean(x), np.std(x, ddof=1)))
        elif family == "exponential":
            stat = _ad_statistic(_expcdf(x, np.mean(x)))
        else:  # "ev" or "extreme value"
            if complex_data:
                _warn("BadDataForDistribution")
                stat = math.nan
            else:
                mu, sigma = _evfit(x)
                stat = _ad_statistic(_evcdf(x, mu, sigma))

    if mctol is not None:
        crit, pvalue = _adtest_mc(stat, n, alpha, family, mctol, rng)
        h = True if math.isnan(stat) else stat > crit
        return ADTestResult(bool(h), float(pvalue), float(stat), float(crit))

    cvs = _composite_critical_values(family, n)
    # CV vs log(alpha) is approximately linear in the upper tail.
    pp = PchipInterpolator(_LOG_ALPHAS, cvs)
    crit = float(pp(math.log(alpha)))

    alpha_outside = alpha < _ALPHAS[0] or alpha > _ALPHAS[-1]
    if alpha < _ALPHAS[0]:
        crit = float(cvs[0])
        _warn("BadAlpha3")
    elif alpha > _ALPHAS[-1]:
        crit = float(cvs[-1])
        _warn("BadAlpha3")

    if stat > cvs[0]:
        _warn("OutOfRangePLow", f"{_ALPHAS[0]:g}")
        pvalue = float(_ALPHAS[0])
    elif stat < cvs[-1]:
        _warn("OutOfRangePHigh", f"{_ALPHAS[-1]:g}")
        pvalue = float(_ALPHAS[-1])
    elif math.isnan(stat):
        # e.g. exponential test with negative mean.
        pvalue = 0.0
    else:
        # Inverse interpolation.  cvs is decreasing; i is the first node below stat.
        below = np.flatnonzero(stat > cvs)
        if below.size == 0:  # stat == cvs[-1] exactly (MATLAB errors here)
            pvalue = float(_ALPHAS[-1])
        else:
            i = below[0]
            log_p, _ = _fzero(lambda t: float(pp(t)) - stat,
                              (_LOG_ALPHAS[i - 1], _LOG_ALPHAS[i]))
            pvalue = math.exp(log_p)

    if math.isnan(stat):
        h = True
    elif alpha_outside:
        h = pvalue < alpha
    else:
        h = stat > crit
    return ADTestResult(bool(h), float(pvalue), float(stat), float(crit))


def _composite_critical_values(family: str, n: int) -> np.ndarray:
    if family == "normal":
        return _NORM_A + _NORM_B / n + _NORM_C / n**2
    if family == "exponential":
        return _EXP_A + _EXP_B / n
    return _EV_A + _EV_B / n**0.5


# --------------------------------------------------------------------------
# Anderson-Darling statistic and its distribution
# --------------------------------------------------------------------------

def _ad_statistic(z: np.ndarray) -> float:
    """A^2 = -n - (1/n) sum (2i-1) [log z_(i) + log(1 - z_(n+1-i))]."""
    n = z.size
    z = np.sort(z)
    w = 2.0 * np.arange(1, n + 1) - 1.0
    with np.errstate(divide="ignore", invalid="ignore"):
        return float(-w @ (np.log(z) + np.log(1.0 - z[::-1])) / n - n)


def _ad_statistic_rows(z_sorted: np.ndarray) -> np.ndarray:
    """Row-wise statistic for an (m, n) array whose rows are sorted CDF values."""
    n = z_sorted.shape[1]
    w = 2.0 * np.arange(1, n + 1) - 1.0
    with np.errstate(divide="ignore", invalid="ignore"):
        return -(np.log(z_sorted) + np.log(1.0 - z_sorted[:, ::-1])) @ w / n - n


def _ad_n(n: int, ad: float) -> float:
    """Pr(A_n < ad) for finite n (Marsaglia & Marsaglia)."""
    x = _adinf_short(ad)
    return x + _errfix(n, x)


def _adinf_short(ad: float) -> float:
    """Quick approximation of the limiting distribution (Marsaglia & Marsaglia)."""
    if ad < 0:
        raise ValueError(_msg("BadAndersonDarlingStatistic"))
    ad = np.float64(ad)  # IEEE semantics (inf/nan) instead of Python float exceptions
    with np.errstate(divide="ignore", invalid="ignore", over="ignore"):
        if ad < 2:
            return float(ad**(-1 / 2) * np.exp(-1.2337 / ad)
                         * (2.00012 + (0.247105 - (0.0649821 - (0.0347962 - (0.0116720
                            - 0.00168691 * ad) * ad) * ad) * ad) * ad))
        if ad >= 2:
            return float(np.exp(-np.exp(1.0776 - (2.30695 - (0.43424 - (0.082433 - (0.008056
                                - 0.0003146 * ad) * ad) * ad) * ad) * ad)))
    return 0.0  # NaN statistic


def _errfix(n: int, x: float) -> float:
    """Correction making adinf_short(A_n) + errfix uniform on [0, 1)."""
    if x < 0 or x > 1:
        raise ValueError(_msg("BadValuesForErrorFunction"))
    with np.errstate(divide="ignore", invalid="ignore"):
        n = np.float64(n)
        c = 0.01265 + 0.1757 / n
        if x < c:
            xc1 = x / c
            g1 = math.sqrt(xc1) * (1 - xc1) * (49 * xc1 - 102)
            return float((0.0037 / n**3 + 0.00078 / n**2 + 0.00006 / n) * g1)
        if x < 0.8:
            xc2 = (x - c) / (0.8 - c)
            g2 = -0.00022633 + (6.54034 - (14.6538 - (14.458 - (8.259
                                - 1.91864 * xc2) * xc2) * xc2) * xc2) * xc2
            return float((0.04213 / n + 0.01365 / n**2) * g2)
        if x >= 0.8:
            return float(1 / n * (-130.2137 + (745.2337 - (1705.091 - (1950.646 - (1116.360
                         - 255.7844 * x) * x) * x) * x) * x) * x)
        return 0.0  # NaN


# Series coefficients for the limiting distribution: [1, (4n+1) prod_k (1/2-k)/k].
_ADINF_TERMS = 500
_ADINF_K = np.concatenate((
    [1.0],
    (4 * np.arange(1, _ADINF_TERMS + 1) + 1)
    * np.cumprod((0.5 - np.arange(1, _ADINF_TERMS + 1)) / np.arange(1, _ADINF_TERMS + 1)),
))


def _ad_inf(z: float) -> float:
    """Limiting distribution Pr(A_inf < z), full-precision series (Marsaglia & Marsaglia)."""
    if z < 0:
        raise ValueError(_msg("BadXForAsymptoticDistribution"))
    if z < 0.02:
        return 0.0
    if z >= 32.4:  # CDF is 1 to double precision
        return 1.0
    return float(_adf(z) @ ((1 / z) * _ADINF_K))


def _adf(z: float) -> np.ndarray:
    """Series terms f(z, j), j = 0..500, each summed until it stops changing."""
    j = np.arange(_ADINF_TERMS + 1)
    t = (4 * j + 1) ** 2 * 1.233700550136170 / z          # (4j+1)^2 pi^2 / (8z)
    c0 = 2.221441469079183 * np.exp(-t) / np.sqrt(t)       # pi exp(-t) / sqrt(2t)
    c1 = 3.937402486430604 * erfc(np.sqrt(t))              # pi sqrt(pi/2) erfc(sqrt(t))
    r = z / 8
    f = c0 + c1 * r
    active = np.ones(j.size, dtype=bool)
    for k in range(2, _ADINF_TERMS + 1):
        c = 1 / (k - 1) * ((k - 3 / 2 - t) * c1 + t * c0)
        r = r * (z / 8) * (1 / k)
        fn = f + c * r
        c0, c1 = c1, c
        converged = fn == f
        f = np.where(active, fn, f)
        active &= ~converged
        if not active.any():
            break
    return f


# --------------------------------------------------------------------------
# Monte-Carlo simulation
# --------------------------------------------------------------------------

def _adtest_mc(stat, n, alpha, family, mctol, rng) -> tuple[float, float]:
    """Simulated critical value and p-value.

    Replications are added until the standard error of the p-value,
    sqrt(p (1 - p) / reps), is below ``mctol``.
    """
    if not isinstance(rng, np.random.RandomState):
        rng = np.random.default_rng(rng)
    vartol = mctol**2
    crit = 0.0
    p = 0.0
    reps_total = 0
    reps_min = 1000.0
    while True:
        reps_old = reps_total
        reps = math.ceil(reps_min - reps_old)
        stats = _simulate_statistics(family, n, reps, rng)

        crit_mc = _prctile(stats, 100 * (1 - alpha))
        p_mc = np.sum(stats > stat) / reps

        reps_total = reps_old + reps
        crit = (reps_old * crit + reps * crit_mc) / reps_total
        p = (reps_old * p + reps * p_mc) / reps_total

        # Standard error of p, with lower bound 1/N when p == 0.
        sepsq = max(p * (1 - p) / reps_total, 1 / reps_total**2)
        if sepsq < vartol:
            return float(crit), float(p)
        # Replications needed to bring the standard error below tolerance.
        reps_min = 1.2 * (reps_total * sepsq) / vartol


def _simulate_statistics(family, n, reps, rng, max_block_elems=2**22) -> np.ndarray:
    """Statistics of ``reps`` samples of size n drawn under the null.

    Samples are drawn in blocks of whole replications, so the random stream is
    consumed in the same order as MATLAB's one-sample-at-a-time loop.
    """
    block = max(1, max_block_elems // max(n, 1))
    out = np.empty(reps)
    for start in range(0, reps, block):
        m = min(block, reps - start)
        with np.errstate(divide="ignore", invalid="ignore"):
            if family == "uniform":
                z = np.sort(rng.random((m, n)), axis=1)
            elif family == "normal":
                x = rng.standard_normal((m, n))
                z = _normcdf(np.sort(x, axis=1), x.mean(axis=1)[:, None],
                             x.std(axis=1, ddof=1)[:, None])
            elif family == "exponential":
                x = -np.log(rng.random((m, n)))               # exprnd(1)
                z = _expcdf(np.sort(x, axis=1), x.mean(axis=1)[:, None])
            else:  # "ev" / "extreme value"
                x = np.log(-np.log(rng.random((m, n))))       # evrnd(0, 1)
                z = np.empty_like(x)
                for row in range(m):
                    mu, sigma = _evfit(x[row])
                    z[row] = _evcdf(np.sort(x[row]), mu, sigma)
        out[start:start + m] = _ad_statistic_rows(z)
    return out


def _prctile(values: np.ndarray, pct: float) -> float:
    """MATLAB's prctile (default 'exact' / midpoint method) for a vector, ignoring NaN."""
    x = np.sort(values)
    n = int(np.count_nonzero(~np.isnan(x)))
    if n == 0:
        return math.nan
    r = (pct / 100) * n + 0.5
    k = math.floor(r)
    r = r - k
    kp1 = min(k + 1, n)
    k = max(k, 1)
    lo, hi = x[k - 1], x[kp1 - 1]
    if r == 0 or lo == hi:
        return float(lo)
    return float(r * hi + (1 - r) * lo)


# --------------------------------------------------------------------------
# Distribution helpers (MATLAB-equivalent numerics)
# --------------------------------------------------------------------------

def _normcdf(x, mu, sigma):
    x, mu, sigma = np.broadcast_arrays(np.asarray(x, float), np.asarray(mu, float),
                                       np.asarray(sigma, float))
    z = (x - mu) / sigma
    p = np.full(z.shape, np.nan)
    zero = sigma == 0
    p[zero & (x < mu)] = 0.0
    p[zero & (x >= mu)] = 1.0
    pos = sigma > 0
    p[pos] = 0.5 * erfc(-z[pos] / math.sqrt(2))
    return p


def _expcdf(x, mu):
    mu = np.where(np.asarray(mu, float) <= 0, np.nan, mu)
    z = np.asarray(x, float) / mu
    z = np.where(z < 0, 0.0, z)
    return -np.expm1(-z)


def _evcdf(x, mu, sigma):
    if sigma <= 0:
        sigma = math.nan
    return -np.expm1(-np.exp((np.asarray(x, float) - mu) / sigma))


def _evfit(x: np.ndarray) -> tuple[float, float]:
    """Maximum likelihood (mu, sigma) of the type I minimum extreme value distribution.

    Port of MATLAB's evfit for uncensored, unweighted data, including its
    fzero tolerance TolX = 1e-6.
    """
    n = x.size
    maxx = np.max(x) if n else math.nan
    rangex = maxx - np.min(x) if n else math.nan
    if n == 0 or not np.isfinite(rangex):
        return math.nan, math.nan
    if rangex < _REALMIN:
        return float(x[0]), 0.0

    # Shift and scale so the root search is well conditioned.
    x0 = (x - maxx) / rangex
    sigmahat = (math.sqrt(6) * np.std(x0, ddof=1)) / math.pi
    wgtmean = np.sum(x0) / n

    def lkeqn(sigma):
        w = np.exp(x0 / sigma)
        return sigma + wgtmean - np.sum(x0 * w) / np.sum(w)

    # Bracket the root of the likelihood equation.
    if lkeqn(sigmahat) > 0:
        upper = sigmahat
        lower = 0.5 * upper
        while lkeqn(lower) > 0:
            upper = lower
            lower = 0.5 * upper
            if lower < _REALMIN:
                raise RuntimeError("evfit: no solution for maximum likelihood estimates.")
    else:
        lower = sigmahat
        upper = 2 * lower
        while lkeqn(upper) < 0:
            lower = upper
            upper = 2 * lower
            if upper > _REALMAX:
                raise RuntimeError("evfit: no solution for maximum likelihood estimates.")

    sigmahat, fval = _fzero(lkeqn, (lower, upper), tol=1e-6)
    if np.spacing(abs(fval)) > 1e-6:
        warnings.warn("evfit: maximum likelihood estimation ill-conditioned.",
                      RuntimeWarning, stacklevel=2)
    muhat = sigmahat * math.log(np.sum(np.exp(x0 / sigmahat)) / n)
    return float(rangex * muhat + maxx), float(rangex * sigmahat)


def _fzero(fun: Callable[[float], float], x0, tol: float = _EPS) -> tuple[float, float]:
    """Root of a scalar function; port of MATLAB's fzero (Brent-Dekker).

    ``x0`` is a bracket ``(a, b)`` with a sign change, or a scalar starting
    point from which a bracket is searched for.  ``tol`` is MATLAB's TolX.
    Returns ``(root, fun(root))``.
    """
    if np.ndim(x0) == 1 and len(x0) == 2:
        a, b = float(x0[0]), float(x0[1])
        fa, fb = float(fun(a)), float(fun(b))
        if not (math.isfinite(fa) and math.isfinite(fb)):
            raise ValueError("fzero: function values at interval endpoints must be finite "
                             "and real.")
        if fa == 0.0:
            return a, fa
        if fb == 0.0:
            return b, fb
        if (fa > 0.0) == (fb > 0.0):
            raise ValueError("fzero: function values at interval endpoints must differ "
                             "in sign.")
    else:
        x = float(x0)
        fx = float(fun(x))
        if fx == 0:
            return x, fx
        if not math.isfinite(fx):
            raise ValueError("fzero: function value at starting guess must be finite and "
                             "real.")
        dx = x / 50 if x != 0 else 1 / 50
        twosqrt = math.sqrt(2)
        a = b = x
        fa = fb = fx
        # Expand an interval around x until the function changes sign.
        while (fa > 0) == (fb > 0):
            dx = twosqrt * dx
            a = x - dx
            fa = float(fun(a))
            if not (math.isfinite(fa) and math.isfinite(a)):
                return math.nan, math.nan
            if (fa > 0) != (fb > 0):
                break
            b = x + dx
            fb = float(fun(b))
            if not (math.isfinite(fb) and math.isfinite(b)):
                return math.nan, math.nan

    fc = fb
    c = d = e = 0.0
    while fb != 0 and a != b:
        # Ensure b is the best estimate and [b, c] brackets the root.
        if (fb > 0) == (fc > 0):
            c, fc = a, fa
            d = e = b - a
        if abs(fc) < abs(fb):
            a, b, c = b, c, b
            fa, fb, fc = fb, fc, fb
        m = 0.5 * (c - b)
        toler = 2.0 * tol * max(abs(b), 1.0)
        if abs(m) <= toler or fb == 0.0:
            break
        if abs(e) < toler or abs(fa) <= abs(fb):
            d = e = m  # bisection
        else:
            s = fb / fa
            if a == c:  # linear interpolation
                p = 2.0 * m * s
                q = 1.0 - s
            else:  # inverse quadratic interpolation
                q = fa / fc
                r = fb / fc
                p = s * (2.0 * m * q * (q - r) - (b - a) * (r - 1.0))
                q = (q - 1.0) * (r - 1.0) * (s - 1.0)
            if p > 0:
                q = -q
            else:
                p = -p
            if 2.0 * p < 3.0 * m * q - abs(toler * q) and p < abs(0.5 * e * q):
                e = d
                d = p / q
            else:
                d = e = m
        a, fa = b, fb
        if abs(d) > toler:
            b = b + d
        elif b > c:
            b = b - toler
        else:
            b = b + toler
        fb = float(fun(b))
    return b, fb
