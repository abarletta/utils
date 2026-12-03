"""Verify the Python ``adtest`` port against MATLAB's ``adtest``.

Builds a deterministic set of test cases, runs them through MATLAB (batch
mode, ``run_adtest_cases.m``) and through ``adtest.py``, and compares outputs,
errors and warnings case by case.

Usage::

    python verify_adtest.py [--matlab PATH] [--report report.md] [--keep DIR]

Comparison modes
----------------
exact
    Deterministic paths (tables, Marsaglia, asymptotic series, root finding,
    ``evfit``).  Outputs must agree to round-off.
mc_exact
    Monte-Carlo with MATLAB ``rng(seed, 'twister')`` and Python
    ``numpy.random.RandomState(seed)``, which produce the same uniform stream.
    The simple (uniform), exponential and extreme value / Weibull simulations
    only use uniforms, so outputs must agree to round-off.
mc_stat
    Monte-Carlo for the normal / lognormal family: MATLAB's ``randn``
    (ziggurat) cannot be reproduced, so the two independent estimates are
    compared statistically (p-values within 5 combined standard errors).

Documented divergences (see the ``adtest`` module docstring) are recognised
and reported separately: MATLAB fails to compute CV (BadAlpha2 for alpha
outside [0.0005, 0.99]; fzero failure for asymptotic alpha = 0.99) while the
Python port returns NaN or the correct root respectively.
"""

from __future__ import annotations

import argparse
import math
import re
import shutil
import subprocess
import sys
import tempfile
import time
import warnings
from collections import defaultdict
from dataclasses import dataclass, field
from pathlib import Path

import numpy as np
from scipy import io as sio
from scipy import stats

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))

import adtest as adt  # noqa: E402

DEFAULT_MATLAB = r"C:\Program Files\MATLAB\R2025b\bin\matlab.exe"

RTOL = 1e-9    # relative tolerance for "exact" comparisons
ATOL = 1e-12   # absolute tolerance for "exact" comparisons


# --------------------------------------------------------------------------
# Cases
# --------------------------------------------------------------------------

@dataclass
class Case:
    id: str
    group: str
    x: np.ndarray
    dist: object = None              # None: default; str: family; tuple: (makedist name, params)
    dist_kind: str = "default"       # default | name | object | value
    alpha: object = None
    mctol: float | None = None
    asymptotic: bool | None = None
    seed: int | None = None
    mode: str = "exact"              # exact | mc_exact | mc_stat


# makedist name -> (parameter names, scipy constructor)
SCIPY_DISTS = {
    "Normal": (("mu", "sigma"), lambda mu, sigma: stats.norm(mu, sigma)),
    "Exponential": (("mu",), lambda mu: stats.expon(scale=mu)),
    "Uniform": (("lower", "upper"), lambda lo, hi: stats.uniform(lo, hi - lo)),
    "Weibull": (("a", "b"), lambda a, b: stats.weibull_min(b, scale=a)),
    "ExtremeValue": (("mu", "sigma"), lambda mu, sigma: stats.gumbel_l(mu, sigma)),
    "Lognormal": (("mu", "sigma"), lambda mu, sigma: stats.lognorm(sigma, scale=math.exp(mu))),
    "Gamma": (("a", "b"), lambda a, b: stats.gamma(a, scale=b)),
    "Logistic": (("mu", "sigma"), lambda mu, sigma: stats.logistic(mu, sigma)),
}

# Samplers matching each makedist object (same parameterisation).
def sample(rng, name, params, n):
    p = params
    if name == "Normal":
        return rng.normal(p[0], p[1], n)
    if name == "Exponential":
        return rng.exponential(p[0], n)
    if name == "Uniform":
        return rng.uniform(p[0], p[1], n)
    if name == "Weibull":
        return p[0] * rng.weibull(p[1], n)
    if name == "ExtremeValue":
        return -rng.gumbel(-p[0], p[1], n)
    if name == "Lognormal":
        return rng.lognormal(p[0], p[1], n)
    if name == "Gamma":
        return rng.gamma(p[0], p[1], n)
    if name == "Logistic":
        return rng.logistic(p[0], p[1], n)
    raise KeyError(name)


DIST_OBJECTS = [
    ("Normal", (0.0, 1.0)), ("Normal", (1.5, 0.3)), ("Exponential", (2.0,)),
    ("Uniform", (-1.0, 3.0)), ("Weibull", (1.5, 2.5)), ("ExtremeValue", (0.5, 2.0)),
    ("Lognormal", (0.2, 0.7)), ("Gamma", (2.0, 1.5)), ("Logistic", (0.0, 1.0)),
]

POSITIVE_GENS = [("Exponential", (1.0,)), ("Lognormal", (0.0, 0.5)), ("Weibull", (2.0, 1.5)),
                 ("Gamma", (3.0, 1.0)), ("Uniform", (0.5, 2.0)), ("Weibull", (1.0, 0.7))]
REAL_GENS = [("Normal", (0.0, 1.0)), ("ExtremeValue", (0.0, 1.0)), ("Logistic", (0.0, 1.0)),
             ("Uniform", (-1.0, 1.0))] + POSITIVE_GENS

FAMILY_SPELLINGS = ["normal", "norm", "NORM", "exponential", "exp", "ev", "extreme value",
                    "extreme", "lognormal", "logn", "weibull", "weib"]
POSITIVE_FAMILIES = {"exponential", "lognormal", "weibull"}


def pick_alpha(rng):
    u = rng.random()
    if u < 0.35:
        return 0.05
    if u < 0.55:
        return float(rng.choice(adt._ALPHAS))
    if u < 0.90:
        return float(np.exp(rng.uniform(np.log(0.0005), np.log(0.99))))
    return float(rng.choice([1e-4, 3e-4, 0.995, 0.999]))


def build_cases() -> list[Case]:
    rng = np.random.default_rng(20261203)
    cases: list[Case] = []

    # --- composite tests ---------------------------------------------------
    sizes = [4, 5, 6, 8, 10, 13, 20, 32, 47, 64, 100, 200, 500, 1000]
    for rep in range(2):
        for spelling in FAMILY_SPELLINGS:
            family = adt._match_family(spelling)
            for n in sizes:
                gens = POSITIVE_GENS if family in POSITIVE_FAMILIES else REAL_GENS
                name, params = gens[rng.integers(len(gens))]
                x = sample(rng, name, params, n)
                alpha = pick_alpha(rng)
                cases.append(Case(f"comp-{spelling}-{n}-{rep}", f"composite:{family}", x,
                                  dist=spelling, dist_kind="name", alpha=alpha))
    # default distribution (no Distribution argument) and row/column orientation
    for n in (4, 9, 30, 150):
        x = rng.standard_normal(n)
        cases.append(Case(f"comp-default-{n}", "composite:normal", x))
        cases.append(Case(f"comp-default-col-{n}", "composite:normal", x.reshape(-1, 1)))

    # --- simple tests ------------------------------------------------------
    sizes = [1, 2, 3, 4, 5, 7, 10, 16, 20, 30, 32, 40, 48, 64, 100, 121, 300, 1000, 2500]
    for rep in range(2):
        for name, params in DIST_OBJECTS:
            for n in sizes:
                if rng.random() < 0.6:          # under the null
                    x = sample(rng, name, params, n)
                else:                           # perturbed alternative
                    x = sample(rng, name, params, n) * rng.uniform(0.7, 1.4) \
                        + rng.uniform(-0.3, 0.3)
                asym = bool(rng.random() < 0.3)
                alpha = pick_alpha(rng)
                cases.append(Case(f"simple-{name}{params}-{n}-{rep}{'-asym' if asym else ''}",
                                  "simple:asymptotic" if asym else "simple:finite", x,
                                  dist=(name, params), dist_kind="object", alpha=alpha,
                                  asymptotic=asym))
    # every tabulated alpha, finite and asymptotic, at sizes straddling table rows
    for a in adt._ALPHAS:
        for n in (2, 6, 30, 40, 50, 300):
            x = rng.standard_normal(n)
            cases.append(Case(f"simple-node-a{a:g}-n{n}", "simple:finite", x,
                              dist=("Normal", (0.0, 1.0)), dist_kind="object", alpha=float(a)))
        x = rng.standard_normal(200)
        cases.append(Case(f"simple-asym-node-a{a:g}", "simple:asymptotic", x,
                          dist=("Normal", (0.0, 1.0)), dist_kind="object", alpha=float(a),
                          asymptotic=True))

    # --- Monte-Carlo -------------------------------------------------------
    seed = 100
    for n in (5, 20, 100):
        for mctol, alpha in ((0.01, 0.05), (0.02, 0.1), (0.005, 0.01)):
            seed += 1
            x = rng.standard_normal(n) * 1.1
            cases.append(Case(f"mc-simple-n{n}-tol{mctol}", "mc:simple", x,
                              dist=("Normal", (0.0, 1.0)), dist_kind="object", alpha=alpha,
                              mctol=mctol, seed=seed, mode="mc_exact"))
    for spelling, mode in (("exp", "mc_exact"), ("ev", "mc_exact"), ("weibull", "mc_exact"),
                           ("norm", "mc_stat"), ("logn", "mc_stat")):
        family = adt._match_family(spelling)
        gens = POSITIVE_GENS if family in POSITIVE_FAMILIES else REAL_GENS
        for n in (6, 25, 80):
            for mctol, alpha in ((0.01, 0.05), (0.02, 0.0001)):
                seed += 1
                name, params = gens[rng.integers(len(gens))]
                x = sample(rng, name, params, n)
                cases.append(Case(f"mc-{spelling}-n{n}-tol{mctol}-a{alpha}", f"mc:{family}", x,
                                  dist=spelling, dist_kind="name", alpha=alpha, mctol=mctol,
                                  seed=seed, mode=mode))

    # --- edge cases --------------------------------------------------------
    N01 = ("Normal", (0.0, 1.0))
    x40 = rng.standard_normal(40)
    edge = [
        ("nan-in-x", np.array([0.3, np.nan, -1.2, 0.8, np.nan, 2.1, -0.4]), "normal", {}),
        ("nan-in-x-simple", np.array([0.3, np.nan, -1.2, 0.8]), N01, {}),
        ("all-nan-simple", np.array([np.nan, np.nan]), N01, {}),
        ("n1-simple-a0.9", x40[:1], N01, {"alpha": 0.9}),
        ("n2-simple-a0.9", x40[:2], N01, {"alpha": 0.9}),
        ("n2-simple-a0.87", x40[:2], N01, {"alpha": 0.87}),
        ("n1-simple-far", np.array([7.0]), N01, {}),
        ("simple-outside-support", np.array([-2.0, 0.1, 0.5, 0.9, 1.5]), ("Uniform", (0.0, 1.0)), {}),
        ("simple-huge-stat", rng.standard_normal(50) + 3.0, N01, {}),
        ("simple-huge-stat-asym", rng.standard_normal(500) + 3.0, N01, {"asymptotic": True}),
        ("simple-tiny-stat-asym", np.array(stats.norm.ppf((np.arange(1, 201) - 0.5) / 200)), N01,
         {"asymptotic": True}),
        ("inf-in-x", np.array([1.0, 2.0, 3.0, np.inf, 5.0]), "normal", {}),
        ("logn-with-zero", np.array([0.0, 1.0, 2.0, 3.0, 4.0]), "logn", {}),
        ("logn-with-neg", np.array([-1.0, 1.0, 2.0, 3.0, 4.0]), "logn", {}),
        ("weib-with-zero", np.array([0.0, 1.0, 2.0, 3.0, 4.0]), "weibull", {}),
        ("weib-with-neg", np.array([-1.0, 1.0, 2.0, 3.0, 4.0]), "weibull", {}),
        ("exp-with-neg", np.array([-1.0, 1.0, 2.0, 3.0, 4.0]), "exp", {}),
        ("exp-neg-mean", np.array([-5.0, 1.0, 2.0, -3.0, -4.0]), "exp", {}),
        ("norm-constant", np.full(5, 2.0), "normal", {}),
        ("ev-constant", np.full(5, 2.0), "ev", {}),
        ("norm-a-low", x40, "normal", {"alpha": 1e-4}),
        ("norm-a-high", x40, "normal", {"alpha": 0.995}),
        ("ev-bimodal", np.r_[rng.normal(0, 0.1, 30), rng.normal(5, 0.1, 30)], "ev", {}),
        ("mixed-int-input", np.array([3, 1, 4, 1, 5, 9, 2, 6, 5, 3]), "normal", {}),
        ("asym-a0.99", x40, N01, {"asymptotic": True, "alpha": 0.99}),
        ("asym-a0.0005", x40, N01, {"asymptotic": True, "alpha": 0.0005}),
        ("simple-a-low", x40, N01, {"alpha": 1e-4}),
        ("simple-a-high", x40, N01, {"alpha": 0.995}),
        ("asym-a-low", x40, N01, {"asymptotic": True, "alpha": 1e-4}),
        # errors
        ("err-matrix", np.array([[1.0, 2.0], [3.0, 4.0]]), "normal", {}),
        ("err-complex", np.array([1 + 1j, 2.0, 3.0, 4.0]), "normal", {}),
        ("err-n3-composite", x40[:3], "normal", {}),
        ("err-asym-composite", x40, "normal", {"asymptotic": True}),
        ("err-asym-default", x40, None, {"asymptotic": True}),
        ("err-asym-mctol", x40, N01, {"asymptotic": True, "mctol": 0.01}),
        ("err-alpha-0", x40, "normal", {"alpha": 0.0}),
        ("err-alpha-1", x40, "normal", {"alpha": 1.0}),
        ("err-alpha-neg", x40, "normal", {"alpha": -0.1}),
        ("err-alpha-nan", x40, "normal", {"alpha": math.nan}),
        ("err-alpha-vec", x40, "normal", {"alpha": np.array([0.05, 0.1])}),
        ("err-mctol-0", x40, "normal", {"mctol": 0.0}),
        ("err-mctol-neg", x40, "normal", {"mctol": -0.01}),
        ("err-dist-ambiguous", x40, "e", {}),
        ("err-dist-ambiguous-ex", x40, "ex", {}),
        ("err-dist-unknown", x40, "gamma", {}),
        ("err-dist-numeric", x40, 5.0, {}),
    ]
    for cid, x, dist, kw in edge:
        if dist is None:
            kind = "default"
        elif isinstance(dist, str):
            kind = "name"
        elif isinstance(dist, tuple):
            kind = "object"
        else:
            kind = "value"
        cases.append(Case(f"edge-{cid}", "edge", np.asarray(x), dist=dist, dist_kind=kind,
                          alpha=kw.get("alpha"), mctol=kw.get("mctol"),
                          asymptotic=kw.get("asymptotic")))
    return cases


# --------------------------------------------------------------------------
# MATLAB side
# --------------------------------------------------------------------------

def case_to_mat(c: Case) -> dict:
    d = {
        "x": c.x if np.iscomplexobj(c.x) else np.asarray(c.x, dtype=float),
        "dist_kind": c.dist_kind,
        "dist_name": "",
        "dist_param_names": np.empty((0,), dtype=object),
        "dist_param_values": np.empty((0,)),
        "dist_value": 0.0,
        "has_alpha": c.alpha is not None,
        "alpha": np.asarray(c.alpha if c.alpha is not None else 0.0, dtype=float),
        "has_mctol": c.mctol is not None,
        "mctol": float(c.mctol) if c.mctol is not None else 0.0,
        "has_asymptotic": c.asymptotic is not None,
        "asymptotic": bool(c.asymptotic),
        "has_seed": c.seed is not None,
        "seed": float(c.seed) if c.seed is not None else 0.0,
    }
    if c.dist_kind == "name":
        d["dist_name"] = c.dist
    elif c.dist_kind == "object":
        name, params = c.dist
        d["dist_name"] = name
        d["dist_param_names"] = np.array(SCIPY_DISTS[name][0], dtype=object)
        d["dist_param_values"] = np.array(params, dtype=float)
    elif c.dist_kind == "value":
        d["dist_value"] = c.dist
    return d


def _mat_str(v) -> str:
    """A MATLAB char loaded by loadmat ('' may come back as an empty array)."""
    return v if isinstance(v, str) else ("" if np.size(v) == 0 else str(v))


def run_matlab(cases: list[Case], matlab: str, workdir: Path) -> dict:
    in_file = workdir / "adtest_cases.mat"
    out_file = workdir / "adtest_matlab_results.mat"
    cell = np.empty((len(cases),), dtype=object)
    for i, c in enumerate(cases):
        cell[i] = case_to_mat(c)
    sio.savemat(in_file, {"cases": cell})
    cmd = (f"addpath('{HERE.as_posix()}'); "
           f"run_adtest_cases('{in_file.as_posix()}', '{out_file.as_posix()}')")
    t0 = time.perf_counter()
    proc = subprocess.run([matlab, "-batch", cmd], capture_output=True, text=True)
    elapsed = time.perf_counter() - t0
    if proc.returncode != 0:
        raise RuntimeError(f"MATLAB failed:\n{proc.stdout}\n{proc.stderr}")
    res = sio.loadmat(out_file, squeeze_me=True)
    res["_elapsed"] = elapsed
    return res


# --------------------------------------------------------------------------
# Python side
# --------------------------------------------------------------------------

@dataclass
class PyResult:
    h: bool = False
    p: float = math.nan
    stat: float = math.nan
    cv: float = math.nan
    error: str = ""
    error_msg: str = ""
    warnings: list[str] = field(default_factory=list)
    elapsed: float = 0.0


def run_python(c: Case) -> PyResult:
    if c.dist_kind == "object":
        name, params = c.dist
        dist = SCIPY_DISTS[name][1](*params)
    elif c.dist_kind == "default":
        dist = "normal"
    else:
        dist = c.dist
    kw = {}
    if c.alpha is not None:
        kw["alpha"] = c.alpha
    if c.mctol is not None:
        kw["mctol"] = c.mctol
    if c.asymptotic is not None:
        kw["asymptotic"] = c.asymptotic
    if c.seed is not None:
        kw["rng"] = np.random.RandomState(c.seed)

    out = PyResult()
    t0 = time.perf_counter()
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        try:
            r = adt.adtest(c.x, dist, **kw)
            out.h, out.p, out.stat, out.cv = r
        except Exception as exc:  # noqa: BLE001 - errors are compared with MATLAB's
            out.error = python_error_id(exc)
            out.error_msg = f"{type(exc).__name__}: {exc}"
    out.elapsed = time.perf_counter() - t0
    out.warnings = [warning_id(str(w.message)) for w in caught
                    if issubclass(w.category, (adt.ADTestWarning, RuntimeWarning))]
    return out


# --------------------------------------------------------------------------
# Message <-> identifier mapping
# --------------------------------------------------------------------------

def _norm_ws(s: str) -> str:
    return " ".join(s.split())


_TEMPLATES = [(f"stats:adtest:{k}",
               re.compile(re.sub(r"\\\{\d\\\}", ".*?", re.escape(_norm_ws(v).rstrip(". ")))))
              for k, v in adt._MESSAGES.items()]


def warning_id(text: str) -> str:
    t = _norm_ws(text)
    for wid, pat in _TEMPLATES:
        if pat.match(t):
            return wid
    if "ill-conditioned" in t.lower():
        return "stats:evfit:IllConditioned"
    return f"?{t[:60]}"


def python_error_id(exc: Exception) -> str:
    t = _norm_ws(str(exc))
    if "partial match for more than one" in t:
        return "stats:internal:getParamVal:AmbiguousValue"
    if "is not a valid choice" in t:
        return "stats:internal:getParamVal:BadValue"
    if t.startswith("evfit: no solution"):
        return "stats:evfit:NoSolution"
    wid = warning_id(t)
    return wid if not wid.startswith("?") else f"?{type(exc).__name__}: {t[:60]}"


def matlab_warnings(text: str) -> list[str]:
    # Interactive MATLAB prints "Warning: ..."; batch mode prints "[\bWarning: ...]\b".
    ids = []
    for line in re.sub(r"[\x00-\x08\x0b-\x1f]", "", str(text)).splitlines():
        m = re.match(r"^\[?Warning:\s*(.*?)\]?\s*$", line)
        if m:
            ids.append(warning_id(m.group(1)))
    return ids


# --------------------------------------------------------------------------
# Comparison
# --------------------------------------------------------------------------

def rel_diff(a: float, b: float) -> float:
    """Relative difference with NaN/Inf handling (0 when both are equal non-finite)."""
    if math.isnan(a) and math.isnan(b):
        return 0.0
    if math.isinf(a) or math.isinf(b) or math.isnan(a) or math.isnan(b):
        return 0.0 if a == b else math.inf
    d = abs(a - b)
    if d <= ATOL:
        return 0.0
    return d / max(abs(b), 1e-300)


def mc_quantile_se(alpha: float, reps: int = 1000) -> float:
    """Standard error of the difference of two independent simulated critical values.

    The (1-alpha) sample quantile of N draws has standard error
    sqrt(alpha (1-alpha) / N) / f(CV), where the density f = -d alpha / d CV is
    taken from the composite-normal table: f = alpha / |dCV / dlog(alpha)|.
    N = 1000 is the minimum number of replications, so this is conservative.
    Only used for the normal family (normal and lognormal tests).
    """
    n_large = 10**6  # slope of the large-n table is representative
    cvs = adt._composite_critical_values("normal", n_large)
    slope = adt.PchipInterpolator(adt._LOG_ALPHAS, cvs).derivative()(
        np.clip(math.log(alpha), adt._LOG_ALPHAS[0], adt._LOG_ALPHAS[-1]))
    density = alpha / abs(float(slope))
    return math.sqrt(2) * math.sqrt(alpha * (1 - alpha) / reps) / density


def abs_diff(a: float, b: float) -> float:
    """Raw absolute difference (0 when both are NaN or the same infinity)."""
    if (math.isnan(a) and math.isnan(b)) or a == b:
        return 0.0
    return abs(a - b)


@dataclass
class Outcome:
    case: Case
    status: str          # pass | divergence | fail
    detail: str = ""
    d_stat: float = 0.0  # relative differences (tested against RTOL)
    d_p: float = 0.0
    d_cv: float = 0.0
    a_stat: float = 0.0  # raw absolute differences (reported)
    a_p: float = 0.0
    a_cv: float = 0.0
    n_warn: int = 0


def compare(c: Case, ml: dict, py: PyResult) -> Outcome:
    if ml["errid"]:
        if py.error == ml["errid"]:
            return Outcome(c, "pass", f"both error {ml['errid']}")
        return Outcome(c, "fail", f"MATLAB error {ml['errid']} vs Python "
                                  f"{py.error or 'no error'} {py.error_msg}")
    if py.error:
        return Outcome(c, "fail", f"Python error {py.error_msg}; MATLAB ran")

    status, notes = "pass", []
    py_warn = list(py.warnings)
    ml_warn = matlab_warnings(ml["warntext"])

    # Documented divergences in the critical value.
    cv_divergence = False
    if ml["cverrid"] == "stats:adtest:BadAlpha2":
        cv_divergence = True
        if math.isnan(py.cv) and "stats:adtest:BadAlpha2" in py_warn:
            py_warn.remove("stats:adtest:BadAlpha2")
            notes.append("MATLAB errors for CV (BadAlpha2); Python CV=NaN + warning")
        else:
            status = "fail"
            notes.append(f"expected NaN CV for BadAlpha2, got {py.cv}")
    elif ml["cverrid"] == "MATLAB:fzero:LengthArg2":
        cv_divergence = True
        alpha = float(c.alpha)
        resid = 1.0 - adt._ad_inf(py.cv) - alpha
        if math.isfinite(py.cv) and abs(resid) < 1e-12:
            notes.append(f"MATLAB fzero fails for CV; Python CV={py.cv:.15g} "
                         f"(1-ADInf(CV)-alpha={resid:.1e})")
        else:
            status = "fail"
            notes.append(f"bad asymptotic CV {py.cv}")
    elif ml["cverrid"]:
        status = "fail"
        notes.append(f"unexpected MATLAB CV error {ml['cverrid']}")

    if py_warn != ml_warn:
        status = "fail"
        notes.append(f"warnings MATLAB {ml_warn} vs Python {py_warn}")

    d_stat = rel_diff(py.stat, ml["stat"])
    d_p = rel_diff(py.p, ml["p"])
    d_cv = 0.0 if cv_divergence else rel_diff(py.cv, ml["cv"])

    if c.mode in ("exact", "mc_exact"):
        if py.h != ml["h"]:
            status = "fail"
            notes.append(f"h MATLAB {ml['h']} vs Python {py.h}")
        for name, d in (("stat", d_stat), ("p", d_p), ("cv", d_cv)):
            if d > RTOL:
                status = "fail"
                notes.append(f"{name} rel diff {d:.2e}")
    else:  # mc_stat: independent random streams
        if d_stat > RTOL:
            status = "fail"
            notes.append(f"stat rel diff {d_stat:.2e}")
        se = math.sqrt(2) * c.mctol
        if abs(py.p - ml["p"]) > 5 * se:
            status = "fail"
            notes.append(f"p differs by {abs(py.p - ml['p']):.4f} > 5 se ({5 * se:.4f})")
        cv_tol = 5 * mc_quantile_se(float(c.alpha))
        if abs(py.cv - ml["cv"]) > cv_tol:
            status = "fail"
            notes.append(f"cv differs by {abs(py.cv - ml['cv']):.4f} > 5 se ({cv_tol:.4f})")
        if py.h != ml["h"] and abs(ml["stat"] - ml["cv"]) > cv_tol:
            status = "fail"
            notes.append(f"h MATLAB {ml['h']} vs Python {py.h} away from the boundary")
        notes.append(f"|dp|={abs(py.p - ml['p']):.4f}, |dcv|={abs(py.cv - ml['cv']):.4f}")

    if status == "pass" and cv_divergence:
        status = "divergence"
    exact = c.mode != "mc_stat"
    return Outcome(c, status, "; ".join(notes), d_stat, d_p, d_cv,
                   abs_diff(py.stat, ml["stat"]),
                   abs_diff(py.p, ml["p"]) if exact else 0.0,
                   abs_diff(py.cv, ml["cv"]) if exact and not cv_divergence else 0.0,
                   len(ml_warn))


# --------------------------------------------------------------------------
# Report
# --------------------------------------------------------------------------

def make_report(outcomes: list[Outcome], ml_elapsed: float, py_elapsed: float) -> str:
    groups: dict[str, list[Outcome]] = defaultdict(list)
    for o in outcomes:
        groups[o.case.group].append(o)

    n_fail = sum(o.status == "fail" for o in outcomes)
    n_div = sum(o.status == "divergence" for o in outcomes)
    lines = [
        "# adtest: Python port vs MATLAB R2025b",
        "",
        f"{len(outcomes)} cases: {len(outcomes) - n_fail - n_div} match, "
        f"{n_div} documented divergences, {n_fail} failures.",
        "",
        f"Tolerance for deterministic and seeded Monte-Carlo cases: relative difference "
        f"<= {RTOL:g} (absolute differences <= {ATOL:g} count as equal). "
        "Warnings and errors must match MATLAB's identifiers in order.",
        "",
        "| group | cases | match | divergence | fail | with warnings | max abs diff stat | "
        "max abs diff p | max abs diff CV |",
        "|---|---:|---:|---:|---:|---:|---:|---:|---:|",
    ]
    for g in sorted(groups):
        os_ = groups[g]
        exact = [o for o in os_ if o.case.mode != "mc_stat"]
        mx = lambda attr: max((getattr(o, attr) for o in exact), default=0.0)  # noqa: E731
        stat_mx = max((o.a_stat for o in os_), default=0.0)
        lines.append(
            f"| {g} | {len(os_)} | {sum(o.status == 'pass' for o in os_)} | "
            f"{sum(o.status == 'divergence' for o in os_)} | "
            f"{sum(o.status == 'fail' for o in os_)} | {sum(o.n_warn > 0 for o in os_)} | "
            f"{stat_mx:.1e} | "
            + (f"{mx('a_p'):.1e} | {mx('a_cv'):.1e} |" if exact else "MC (statistical) | "
               "MC (statistical) |"))
    mc_stat = [o for o in outcomes if o.case.mode == "mc_stat"]
    if mc_stat:
        lines += ["", "## Monte-Carlo, normal family (independent random streams)", "",
                  "| case | mctol | detail |", "|---|---:|---|"]
        lines += [f"| {o.case.id} | {o.case.mctol} | {o.detail} |" for o in mc_stat]
    div = [o for o in outcomes if o.status == "divergence"]
    if div:
        lines += ["", "## Documented divergences", "", "| case | detail |", "|---|---|"]
        lines += [f"| {o.case.id} | {o.detail} |" for o in div]
    fails = [o for o in outcomes if o.status == "fail"]
    lines += ["", "## Failures", ""]
    lines += [f"- `{o.case.id}`: {o.detail}" for o in fails] or ["None."]
    lines += ["", f"Run time: MATLAB batch {ml_elapsed:.1f} s (including start-up), "
                  f"Python {py_elapsed:.1f} s."]
    return "\n".join(lines) + "\n"


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--matlab", default=shutil.which("matlab") or DEFAULT_MATLAB)
    ap.add_argument("--report", type=Path, default=HERE / "report.md")
    ap.add_argument("--keep", type=Path, help="directory to keep the .mat exchange files in")
    args = ap.parse_args(argv)

    cases = build_cases()
    print(f"{len(cases)} cases")

    workdir = args.keep or Path(tempfile.mkdtemp(prefix="adtest_verify_"))
    workdir.mkdir(parents=True, exist_ok=True)
    ml = run_matlab(cases, args.matlab, workdir)
    print(f"MATLAB done in {ml['_elapsed']:.1f} s")

    outcomes, py_elapsed = [], 0.0
    for i, c in enumerate(cases):
        mlc = {
            "h": bool(ml["H"][i]), "p": float(ml["P"][i]), "stat": float(ml["STAT"][i]),
            "cv": float(ml["CV"][i]), "errid": _mat_str(ml["ERRID"][i]),
            "cverrid": _mat_str(ml["CVERRID"][i]), "warntext": _mat_str(ml["WARNTEXT"][i]),
        }
        py = run_python(c)
        py_elapsed += py.elapsed
        outcomes.append(compare(c, mlc, py))
    print(f"Python done in {py_elapsed:.1f} s")

    report = make_report(outcomes, ml["_elapsed"], py_elapsed)
    args.report.write_text(report, encoding="utf-8")
    print(report)
    return 1 if any(o.status == "fail" for o in outcomes) else 0


if __name__ == "__main__":
    sys.exit(main())
