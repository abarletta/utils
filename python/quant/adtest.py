"""Anderson-Darling goodness-of-fit test.

Tests whether a sample comes from a given continuous distribution using the
Anderson-Darling statistic

    A^2 = -n - (1/n) * sum_i (2i - 1) [log F(x_(i)) + log(1 - F(x_(n+1-i)))],

where x_(1) <= ... <= x_(n) is the ordered sample and F the hypothesised CDF.

Two kinds of test are supported:

* **Simple hypothesis**: ``distribution`` is fully specified (any object with a
  ``cdf`` method, such as a frozen ``scipy.stats`` distribution, or a CDF
  callable).  P-values come from the finite-sample approximation of Marsaglia
  & Marsaglia (2004), from the limiting distribution (``asymptotic=True``) or
  from Monte-Carlo simulation (``mctol``).
* **Composite hypothesis**: ``distribution`` names a family (``"normal"``,
  ``"exponential"``, ``"ev"``/``"extreme value"``, ``"lognormal"``,
  ``"weibull"``) whose parameters are estimated from the data.  P-values come
  from tabulated critical values or from Monte-Carlo simulation (``mctol``).

The algorithm and its tables are equivalent to MATLAB's ``adtest``
(Statistics and Machine Learning Toolbox), used as the reference
implementation.

References
----------
D'Agostino and Stephens, *Goodness-Of-Fit Techniques*, Marcel-Dekker, 1986.
Marsaglia, G. and Marsaglia, J. C. W. (2004), "Evaluating the Anderson-Darling
distribution", *Journal of Statistical Software*, 9(2).
Stephens, M. A. (1974), "EDF Statistics for Goodness of Fit and Some
Comparisons", *Journal of the American Statistical Association*.
Pettitt, A. N. (1977), "Testing the Normality of Several Independent Samples
Using the Anderson-Darling Statistic", *JRSS Series C*, 26(2).
"""

from __future__ import annotations

import math
import warnings
from typing import Any, Callable, NamedTuple, Union

import numpy as np
from numpy.typing import ArrayLike
from scipy import stats
from scipy.interpolate import PchipInterpolator
from scipy.optimize import brentq, elementwise
from scipy.special import erfc

__all__ = ["adtest", "ADTestResult", "ADTestWarning"]


class ADTestWarning(UserWarning):
    """Warning issued by :func:`adtest`."""


class ADTestResult(NamedTuple):
    """Result of :func:`adtest`."""

    h: bool
    """True if the null hypothesis is rejected at significance level ``alpha``."""
    pvalue: float
    """P-value of the test."""
    statistic: float
    """Anderson-Darling test statistic."""
    critical_value: float
    """Critical value of the test at significance level ``alpha``."""


# A family name, an object exposing ``cdf`` (e.g. a frozen scipy.stats
# distribution) or a CDF callable.
Distribution = Union[str, Callable[[np.ndarray], ArrayLike], Any]


def _warn(message: str, stacklevel: int = 4) -> None:
    # Default depth: _warn -> _simple_test/_composite_test -> adtest -> caller.
    warnings.warn(message, ADTestWarning, stacklevel=stacklevel)


# --------------------------------------------------------------------------
# Tables
# --------------------------------------------------------------------------

_ALPHAS = np.array([0.0005, 0.001, 0.0015, 0.002, 0.005, 0.01, 0.025, 0.05, 0.1, 0.15,
                    0.2, 0.25, 0.3, 0.35, 0.4, 0.45, 0.5, 0.55, 0.6, 0.65, 0.7, 0.75,
                    0.8, 0.85, 0.9, 0.95, 0.99])
_LOG_ALPHAS = np.log(_ALPHAS)

# Composite tests: critical values modelled as A_n = a + b/n + c/n^2 (normal),
# a + b/n (exponential) and a + b/sqrt(n) (extreme value), with coefficients
# fitted separately for each significance level (improved Pettitt method).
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

_EXP_A = np.array([3.2371, 2.9303, 2.7541, 2.6307, 2.2454, 1.9621, 1.5928, 1.3223, 1.0621,
                   0.9153, 0.8134, 0.7355, 0.6725, 0.6194, 0.5734, 0.5326, 0.4957, 0.4617,
                   0.4301, 0.4001, 0.3712, 0.3428, 0.3144, 0.2849, 0.2527, 0.2131, 0.1581])
_EXP_B = np.array([1.6146, 0.8716, 0.4715, 0.2066, -0.4682, -0.7691, -0.7388, -0.5758,
                   -0.4036, -0.3142, -0.2564, -0.2152, -0.1845, -0.1607, -0.1409, -0.1239,
                   -0.1084, -0.0942, -0.0807, -0.0674, -0.0537, -0.0401, -0.0261, -0.0116,
                   0.0047, 0.0275, 0.0780])

_EV_A = np.array([1.6473, 1.5095, 1.4301, 1.3742, 1.1974, 1.0667, 0.8961, 0.7683, 0.6416,
                  0.5680, 0.5156, 0.4744, 0.4405, 0.4115, 0.3858, 0.3626, 0.3415, 0.3217,
                  0.3029, 0.2848, 0.2672, 0.2496, 0.2315, 0.2124, 0.1909, 0.1633, 0.1223])
_EV_B = np.array([-0.7097, -0.5934, -0.5328, -0.4930, -0.3708, -0.2973, -0.2075, -0.1449,
                  -0.0892, -0.0619, -0.0442, -0.0302, -0.0196, -0.0112, -0.0039, 0.0024,
                  0.0074, 0.0122, 0.0167, 0.0207, 0.0245, 0.0282, 0.0323, 0.0371, 0.0436,
                  0.0549, 0.0813])

# Simple test, finite-sample critical values: rows = sample sizes, columns = _ALPHAS.
# The rows labelled n=48 and n=32 are stored in that order, i.e. reversed with
# respect to _SAMPLE_SIZES, as in the reference implementation.  Critical
# values for 24 < n < 64 inherit this ordering.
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
    [6.6468, 5.9877, 5.6087, 5.3425, 4.5075, 3.8869, 3.0837, 2.4963, 1.9347, 1.6218, 1.4082, 1.2474, 1.1193, 1.0132, 0.9226, 0.8436, 0.7732, 0.7097, 0.6513, 0.5969, 0.5455, 0.4960, 0.4474, 0.3980, 0.3455, 0.2832, 0.2016],  # n=48
    [6.6634, 5.9980, 5.6169, 5.3497, 4.5127, 3.8912, 3.0868, 2.4983, 1.9356, 1.6221, 1.4081, 1.2472, 1.1190, 1.0128, 0.9222, 0.8431, 0.7728, 0.7092, 0.6508, 0.5965, 0.5451, 0.4956, 0.4470, 0.3977, 0.3453, 0.2830, 0.2017],  # n=32
    [6.6385, 5.9825, 5.6046, 5.3389, 4.5049, 3.8848, 3.0822, 2.4953, 1.9343, 1.6217, 1.4082, 1.2475, 1.1195, 1.0134, 0.9228, 0.8438, 0.7735, 0.7099, 0.6516, 0.5972, 0.5458, 0.4962, 0.4476, 0.3982, 0.3456, 0.2833, 0.2016],  # n=64
    [6.6318, 5.9783, 5.6012, 5.3360, 4.5028, 3.8830, 3.0809, 2.4944, 1.9339, 1.6215, 1.4082, 1.2476, 1.1197, 1.0136, 0.9230, 0.8440, 0.7737, 0.7101, 0.6517, 0.5974, 0.5459, 0.4964, 0.4477, 0.3984, 0.3457, 0.2833, 0.2015],  # n=88
    [6.6297, 5.9770, 5.6001, 5.3350, 4.5021, 3.8825, 3.0805, 2.4942, 1.9338, 1.6215, 1.4082, 1.2476, 1.1197, 1.0136, 0.9231, 0.8441, 0.7738, 0.7102, 0.6518, 0.5974, 0.5460, 0.4965, 0.4478, 0.3984, 0.3458, 0.2834, 0.2015],  # n=100
    [6.6262, 5.9748, 5.5984, 5.3335, 4.5010, 3.8816, 3.0798, 2.4937, 1.9336, 1.6214, 1.4082, 1.2477, 1.1198, 1.0137, 0.9232, 0.8442, 0.7739, 0.7103, 0.6519, 0.5975, 0.5461, 0.4966, 0.4479, 0.3985, 0.3458, 0.2834, 0.2015],  # n=128
    [6.6201, 5.9709, 5.5953, 5.3308, 4.4990, 3.8800, 3.0787, 2.4930, 1.9333, 1.6213, 1.4082, 1.2478, 1.1199, 1.0139, 0.9234, 0.8443, 0.7740, 0.7105, 0.6521, 0.5977, 0.5463, 0.4967, 0.4480, 0.3986, 0.3459, 0.2834, 0.2015],  # n=256
    [6.6127, 5.9694, 5.5955, 5.3314, 4.4982, 3.87813, 3.0775, 2.4924, 1.9330, 1.6212, 1.4082, 1.2479, 1.1201, 1.0140, 0.9235, 0.8445, 0.7742, 0.7106, 0.6523, 0.5979, 0.5464, 0.4969, 0.4481, 0.3987, 0.3460, 0.2835, 0.2015],  # n=Inf
])
# Interpolation grid in 1/n, ascending, with the matching table rows.
_INV_SIZES = (1.0 / _SAMPLE_SIZES)[::-1]
_FINITE_CVS_BY_INV_SIZE = _FINITE_CVS[::-1]

_FAMILIES = ("normal", "exponential", "ev", "lognormal", "weibull", "extreme value")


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
    rng: int | np.random.Generator | None = None,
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
          ``"extreme value"``, the type I minimum extreme value / Gumbel
          distribution), ``"lognormal"`` or ``"weibull"``.  Names are
          case-insensitive and may be abbreviated to any unambiguous prefix
          (``"norm"``, ``"exp"``, ``"logn"``, ``"weib"``, ...).
        * A fully specified distribution for a *simple* test: any object with
          a ``cdf`` method (e.g. ``scipy.stats.norm(0, 1)``) or a callable
          returning the CDF evaluated at an array of points.
    alpha : float, default 0.05
        Significance level, strictly between 0 and 1.  The tabulated
        critical values cover [0.0005, 0.99]; outside that range use
        ``mctol`` (or ``asymptotic=True`` for a simple test).
    mctol : float, optional
        If given, compute the p-value and critical value by Monte-Carlo
        simulation, with enough replications that the standard error of the
        p-value is below ``mctol``.
    asymptotic : bool, default False
        Use the limiting distribution of the statistic.  Only valid for a
        simple test without ``mctol``; recommended for n > 120.
    rng : int or numpy.random.Generator, optional
        Random source for the Monte-Carlo simulation, passed to
        :func:`numpy.random.default_rng`.

    Returns
    -------
    ADTestResult
        Named tuple ``(h, pvalue, statistic, critical_value)``.  ``h`` is True
        when the null hypothesis is rejected at level ``alpha``.

    Raises
    ------
    ValueError
        For invalid arguments, an empty sample, or fewer than 4 observations
        in a composite test.

    Warns
    -----
    ADTestWarning
        When the p-value is clipped to the tabulated range, the sample is too
        small for the requested approximation, ``alpha`` lies outside the
        tabulated range, or the data are incompatible with the distribution.

    Notes
    -----
    Degenerate data (constant samples, infinite values, a negative mean in
    the exponential test) give a NaN statistic, a p-value of 0 and a
    rejection.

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
        raise ValueError("asymptotic=True requires a fully specified distribution, "
                         "not a distribution family.")
    if asymptotic and mctol is not None:
        raise ValueError("asymptotic=True cannot be combined with mctol.")

    x = _as_real_vector(x)
    x = x[~np.isnan(x)]
    if x.size == 0:
        raise ValueError("x must contain at least one non-NaN value.")

    alpha = _as_scalar(alpha)
    if alpha is None or not 0 < alpha < 1:
        raise ValueError("alpha must be a scalar strictly between 0 and 1.")

    if mctol is not None:
        mctol = _as_scalar(mctol)
        if mctol is None or not mctol > 0:
            raise ValueError("mctol must be a positive scalar.")

    if isinstance(distribution, str):
        return _composite_test(x, _match_family(distribution), alpha, mctol, rng)
    if is_dist_object:
        cdf = distribution.cdf if hasattr(distribution, "cdf") else distribution
        return _simple_test(x, cdf, alpha, mctol, asymptotic, rng)
    raise ValueError("distribution must be a family name, an object with a cdf method, "
                     "or a CDF callable.")


# --------------------------------------------------------------------------
# Argument handling
# --------------------------------------------------------------------------

def _as_real_vector(x: ArrayLike) -> np.ndarray:
    arr = np.asarray(x)
    is_vector = arr.ndim <= 1 or (arr.ndim == 2 and 1 in arr.shape)
    if np.iscomplexobj(arr) or not is_vector:
        raise ValueError("x must be a real vector.")
    try:
        return arr.astype(float).ravel()
    except (TypeError, ValueError):
        raise ValueError("x must be a real vector.") from None


def _as_scalar(value: Any) -> float | None:
    """Return ``value`` as a float if it is a real numeric scalar, else None."""
    arr = np.asarray(value)
    if arr.size != 1 or arr.dtype.kind not in "biuf":
        return None
    return float(arr.item())


def _match_family(name: str) -> str:
    """Resolve a case-insensitive, unambiguous prefix of a family name."""
    lowered = name.lower()
    matches = [f for f in _FAMILIES if lowered and f.startswith(lowered)]
    if len(matches) > 1:
        matches = [f for f in matches if f == lowered]
        if len(matches) != 1:
            raise ValueError(f"Ambiguous distribution name {name!r}; "
                             f"choose one of {', '.join(map(repr, _FAMILIES))}.")
    if not matches:
        raise ValueError(f"Unknown distribution name {name!r}; "
                         f"choose one of {', '.join(map(repr, _FAMILIES))}.")
    return "ev" if matches[0] == "extreme value" else matches[0]


# --------------------------------------------------------------------------
# Simple hypothesis (fully specified distribution)
# --------------------------------------------------------------------------

def _simple_test(x, cdf, alpha, mctol, asymptotic, rng) -> ADTestResult:
    n = x.size
    stat = float(_ad_statistic(np.asarray(cdf(x), dtype=float).reshape(n)))

    if mctol is not None:
        crit, pvalue = _monte_carlo(stat, n, alpha, "uniform", mctol, rng)
    elif asymptotic:
        if n <= 120:
            _warn(f"The asymptotic distribution is inaccurate for sample size {n}; "
                  "the finite-sample approximation is recommended for n <= 120.")
        pvalue = 1.0 - _ad_inf(stat)
        # _ad_inf is 0 below 0.02 and 1 from 32.4, so this always brackets the root.
        crit = brentq(lambda a: _ad_inf(a) - (1.0 - alpha), 0.02, 32.4)
    else:
        if n == 1:
            # Exact distribution for n = 1, valid for stat >= log(4) - 1 (always the case).
            pvalue = 1.0 - math.sqrt(max(1.0 - 4.0 * math.exp(-1.0 - stat), 0.0))
        else:
            if n < 4:
                _warn("The p-value may not be accurate to 4 digits for fewer than "
                      "4 observations.")
            pvalue = 1.0 - _ad_n(n, stat)
        crit = _finite_sample_cv(n, alpha)

    return ADTestResult(bool(pvalue < alpha), float(pvalue), stat, float(crit))


def _finite_sample_cv(n: int, alpha: float) -> float:
    """Bilinear interpolation of the finite-sample table in (1/n, log(alpha))."""
    if not _ALPHAS[0] <= alpha <= _ALPHAS[-1]:
        _warn(f"alpha is outside the tabulated range [{_ALPHAS[0]:g}, {_ALPHAS[-1]:g}]; "
              "the critical value is NaN. Use mctol or asymptotic=True to compute it.",
              stacklevel=5)
        return math.nan
    # Interpolate each row in log(alpha), then across 1/n.  np.interp returns
    # node values exactly, so NaN entries (n=1, alpha >= 0.9) only propagate
    # when they are actually needed.
    log_alpha = math.log(alpha)
    by_size = [np.interp(log_alpha, _LOG_ALPHAS, row) for row in _FINITE_CVS_BY_INV_SIZE]
    return float(np.interp(1.0 / n, _INV_SIZES, by_size))


# --------------------------------------------------------------------------
# Composite hypothesis (parameters estimated from the data)
# --------------------------------------------------------------------------

def _composite_test(x, family, alpha, mctol, rng) -> ADTestResult:
    n = x.size
    if n < 4:
        raise ValueError("The composite test requires at least 4 non-NaN observations.")

    # Lognormal and Weibull data are tested as normal and extreme value data on
    # the log scale; negative values have no logarithm.
    incompatible = False
    if family in ("lognormal", "weibull"):
        incompatible = bool(np.any(x < 0))
        with np.errstate(divide="ignore", invalid="ignore"):
            x = np.log(x)
        family = "normal" if family == "lognormal" else "ev"

    if incompatible:
        _warn("The data contain negative values, which are incompatible with this "
              "distribution; the p-value is set to 0.")
        stat = math.nan
    else:
        stat = float(_ad_statistic(_fitted_cdf(family, x)))

    if mctol is not None:
        crit, pvalue = _monte_carlo(stat, n, alpha, family, mctol, rng)
        h = math.isnan(stat) or stat > crit
        return ADTestResult(bool(h), float(pvalue), stat, float(crit))

    cvs = _composite_critical_values(family, n)
    # Critical values are close to linear in log(alpha); interpolate monotonically.
    pp = PchipInterpolator(_LOG_ALPHAS, cvs)
    alpha_in_table = _ALPHAS[0] <= alpha <= _ALPHAS[-1]
    if alpha_in_table:
        crit = float(pp(math.log(alpha)))
    else:
        crit = float(cvs[0] if alpha < _ALPHAS[0] else cvs[-1])
        _warn(f"alpha is outside the tabulated range [{_ALPHAS[0]:g}, {_ALPHAS[-1]:g}]; "
              "the critical value is the nearest tabulated one and may be inaccurate. "
              "Use mctol for more accurate results.")

    if math.isnan(stat):
        pvalue = 0.0
    elif stat > cvs[0]:
        _warn(f"The p-value is below the smallest tabulated value; returning {_ALPHAS[0]:g}.")
        pvalue = float(_ALPHAS[0])
    elif stat < cvs[-1]:
        _warn(f"The p-value is above the largest tabulated value; returning {_ALPHAS[-1]:g}.")
        pvalue = float(_ALPHAS[-1])
    else:
        # Invert the interpolant: pvalue is the alpha whose critical value is stat.
        # A statistic equal to the last knot can lose its root to round-off; the
        # linear inverse is exact at the knots.
        roots = pp.solve(stat, extrapolate=False)
        log_p = roots[0] if roots.size else np.interp(stat, cvs[::-1], _LOG_ALPHAS[::-1])
        pvalue = math.exp(log_p)

    if math.isnan(stat):
        h = True
    elif alpha_in_table:
        h = stat > crit
    else:
        h = pvalue < alpha
    return ADTestResult(bool(h), pvalue, stat, crit)


def _composite_critical_values(family: str, n: int) -> np.ndarray:
    if family == "normal":
        return _NORM_A + _NORM_B / n + _NORM_C / n**2
    if family == "exponential":
        return _EXP_A + _EXP_B / n
    return _EV_A + _EV_B / math.sqrt(n)


def _fitted_cdf(family: str, x: np.ndarray) -> np.ndarray:
    """CDF of ``family`` fitted to ``x``, evaluated at ``x``.

    For a 2-D array, each row is a separate sample (fitted separately).
    """
    with np.errstate(invalid="ignore", divide="ignore"):
        if family == "normal":
            mu = x.mean(axis=-1, keepdims=True)
            sigma = x.std(axis=-1, ddof=1, keepdims=True)
            return stats.norm.cdf(x, mu, sigma)
        if family == "exponential":
            return stats.expon.cdf(x, scale=x.mean(axis=-1, keepdims=True))
    rows = np.atleast_2d(x)
    loc, scale = _fit_extreme_value(rows)
    return stats.gumbel_l.cdf(rows, loc[:, None], scale[:, None]).reshape(x.shape)


def _fit_extreme_value(x: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """Maximum likelihood (loc, scale) of the minimum extreme value distribution.

    Each row of the 2-D array ``x`` is fitted separately, all rows at once.
    Rows without a fit (constant or non-finite values) give NaN.
    """
    loc = np.full(x.shape[0], np.nan)
    scale = np.full(x.shape[0], np.nan)
    top = x.max(axis=-1)
    spread = top - x.min(axis=-1)
    ok = np.isfinite(spread) & (spread > 0)
    if not ok.any():
        return loc, scale
    # Standardise each row to [-1, 0] with its maximum at 0, so exp(y / s) <= 1.
    y = (x[ok] - top[ok, None]) / spread[ok, None]
    y_mean = y.mean(axis=-1)

    # The likelihood equation for the scale s: score(s) = 0, with score
    # increasing in s.  ``i`` selects the rows still being solved.
    def score(s, i):
        w = np.exp(y[i] / s[..., None])
        return s + y_mean[i] - np.sum(y[i] * w, axis=-1) / np.sum(w, axis=-1)

    rows = np.arange(y.shape[0])
    upper = -y_mean  # score(upper) >= 0 because the weighted mean of y is <= 0
    bracket = elementwise.bracket_root(score, 0.5 * upper, upper, xmin=0, xmax=upper,
                                       args=(rows,))
    s = elementwise.find_root(score, bracket.bracket, args=(rows,)).x
    mu = s * np.log(np.mean(np.exp(y / s[:, None]), axis=-1))
    loc[ok] = top[ok] + spread[ok] * mu
    scale[ok] = spread[ok] * s
    return loc, scale


# --------------------------------------------------------------------------
# Anderson-Darling statistic and its distribution
# --------------------------------------------------------------------------

def _ad_statistic(z: np.ndarray) -> np.ndarray:
    """Statistic for CDF values ``z`` (along the last axis, any order)."""
    z = np.sort(z, axis=-1)
    n = z.shape[-1]
    w = 2.0 * np.arange(1, n + 1) - 1.0
    with np.errstate(divide="ignore", invalid="ignore"):
        return -(np.log(z) + np.log1p(-z[..., ::-1])) @ w / n - n


def _ad_n(n: int, ad: float) -> float:
    """Pr(A_n < ad) for finite n (Marsaglia & Marsaglia)."""
    x = _adinf_short(ad)
    return x + _errfix(n, x)


def _adinf_short(ad: float) -> float:
    """Approximation of the limiting distribution, accurate to about 7 digits."""
    if ad < 0:
        raise ValueError("The Anderson-Darling statistic must be non-negative.")
    ad = np.float64(ad)  # inf/nan instead of exceptions for extreme statistics
    with np.errstate(divide="ignore", invalid="ignore", over="ignore"):
        if ad < 2:
            return float(ad**-0.5 * np.exp(-1.2337 / ad)
                         * (2.00012 + (0.247105 - (0.0649821 - (0.0347962 - (0.0116720
                            - 0.00168691 * ad) * ad) * ad) * ad) * ad))
        if ad >= 2:
            return float(np.exp(-np.exp(1.0776 - (2.30695 - (0.43424 - (0.082433 - (0.008056
                                - 0.0003146 * ad) * ad) * ad) * ad) * ad)))
    return 0.0  # NaN statistic


def _errfix(n: int, x: float) -> float:
    """Correction making _adinf_short(A_n) + _errfix uniform on [0, 1)."""
    if not 0 <= x <= 1:
        raise ValueError("The finite-sample correction is only defined on [0, 1].")
    c = 0.01265 + 0.1757 / n
    if x < c:
        xc = x / c
        g = math.sqrt(xc) * (1 - xc) * (49 * xc - 102)
        return (0.0037 / n**3 + 0.00078 / n**2 + 0.00006 / n) * g
    if x < 0.8:
        xc = (x - c) / (0.8 - c)
        g = -0.00022633 + (6.54034 - (14.6538 - (14.458 - (8.259
                           - 1.91864 * xc) * xc) * xc) * xc) * xc
        return (0.04213 / n + 0.01365 / n**2) * g
    return (-130.2137 + (745.2337 - (1705.091 - (1950.646 - (1116.360
            - 255.7844 * x) * x) * x) * x) * x) * x / n


# Series coefficients of the limiting distribution: [1, (4j+1) prod_{k<=j} (1/2-k)/k].
_ADINF_TERMS = 500
_J = np.arange(1, _ADINF_TERMS + 1)
_ADINF_K = np.concatenate(([1.0], (4 * _J + 1) * np.cumprod((0.5 - _J) / _J)))


def _ad_inf(z: float) -> float:
    """Limiting distribution Pr(A_inf < z), full-precision series (Marsaglia & Marsaglia)."""
    if z < 0:
        raise ValueError("The limiting distribution is only defined for non-negative values.")
    if z < 0.02:
        return 0.0
    if z >= 32.4:  # 1 to double precision
        return 1.0
    return float(_adf(z) @ _ADINF_K / z)


def _adf(z: float) -> np.ndarray:
    """Series terms f(z, j), j = 0..500, each summed until it stops changing."""
    j = np.arange(_ADINF_TERMS + 1)
    t = (4 * j + 1) ** 2 * (math.pi**2 / 8) / z
    c0 = math.pi * np.exp(-t) / np.sqrt(2 * t)
    c1 = math.pi * math.sqrt(math.pi / 2) * erfc(np.sqrt(t))
    r = z / 8
    f = c0 + c1 * r
    active = np.ones(j.size, dtype=bool)
    for k in range(2, _ADINF_TERMS + 1):
        c = ((k - 1.5 - t) * c1 + t * c0) / (k - 1)
        r *= z / 8 / k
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

def _monte_carlo(stat, n, alpha, family, mctol, rng) -> tuple[float, float]:
    """Simulated critical value and p-value.

    Replications are added until the standard error of the p-value,
    sqrt(p (1 - p) / reps), is below ``mctol``.
    """
    rng = np.random.default_rng(rng)
    crit = p = 0.0
    total, target = 0, 1000.0
    while True:
        reps = math.ceil(target - total)
        sims = _simulate_statistics(family, n, reps, rng)
        new_total = total + reps
        crit_batch = np.percentile(sims, 100 * (1 - alpha), method="hazen")
        crit = (total * crit + reps * crit_batch) / new_total
        p = (total * p + np.count_nonzero(sims > stat)) / new_total
        total = new_total

        # Standard error of p, bounded below by 1/total for p == 0.
        variance = max(p * (1 - p) / total, 1 / total**2)
        if variance < mctol**2:
            return float(crit), float(p)
        # Replications needed to bring the standard error below tolerance.
        target = 1.2 * total * variance / mctol**2


def _simulate_statistics(family, n, reps, rng, max_block_elems=2**22) -> np.ndarray:
    """Statistics of ``reps`` samples of size n drawn under the null (in blocks)."""
    rows = max(1, max_block_elems // n)
    out = np.empty(reps)
    for start in range(0, reps, rows):
        size = (min(rows, reps - start), n)
        if family == "uniform":
            z = rng.random(size)
        elif family == "normal":
            z = _fitted_cdf(family, rng.standard_normal(size))
        elif family == "exponential":
            z = _fitted_cdf(family, rng.standard_exponential(size))
        else:  # "ev": minimum extreme value
            z = _fitted_cdf(family, -rng.gumbel(size=size))
        out[start:start + size[0]] = _ad_statistic(z)
    return out
