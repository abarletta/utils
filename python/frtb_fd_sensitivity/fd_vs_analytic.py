"""
Analytical vs 1bp forward-difference node sensitivities of fixed-rate bullet bonds
to the zero curve on the FRTB SA GIRR tenor grid.

Model
-----
Zero curve r(t), continuous compounding, node values r_k at the FRTB grid
T_k in {0.25, 0.5, 1, 2, 3, 5, 10, 15, 20, 30}. Interpolation is linear in the
node values, r(t) = sum_k w_k(t) r_k, with flat extrapolation outside [T_1, T_K]:
  - 'linear' : piecewise linear on zero rates  (w_k >= 0, local support)
  - 'spline' : natural cubic spline on zero rates (w_k can be < 0, non-local)

Bond (single product, dirty price):
  P = sum_i CF_i exp(-r(t_i) t_i),  CF_i = N c/f (+N at maturity)

Sensitivities to node k (per unit rate):
  analytic   A_k   = -sum_i CF_i DF_i t_i w_ik
  forward FD F_k   = [P(r + h e_k) - P(r)] / h,  h = 1bp  (FRTB MAR21.8 definition)
  exact error      F_k - A_k = (h/2) G_k - (h^2/6) L_k + O(h^3)
                   G_k = sum CF DF t^2 w^2,  L_k = sum CF DF t^3 w^3

Outputs (in ./out): report.md, observations.parquet, PNG figures.
"""
from __future__ import annotations

import itertools
import pathlib
import time

import numpy as np
import pyarrow as pa
import pyarrow.parquet as pq
from scipy.interpolate import CubicSpline

# ----------------------------------------------------------------------------- config
TENORS = np.array([0.25, 0.5, 1.0, 2.0, 3.0, 5.0, 10.0, 15.0, 20.0, 30.0])
K = TENORS.size
H = 1e-4                                   # bump size: 1bp
U = 2.0 ** -53                             # unit roundoff (float64)

NOTIONALS = np.array([-1e8, -1e6, -1e4, 1e4, 1e6, 1e8])
COUPONS = np.array([0.0, 0.01, 0.025, 0.05, 0.08, 0.12])
FREQS = np.array([1, 2])
MATURITIES = np.array([0.25, 0.4, 0.5, 0.75, 1.0, 1.3, 2.0, 2.7, 3.0, 4.0, 5.0,
                       6.5, 7.0, 8.3, 10.0, 12.0, 15.0, 17.5, 20.0, 25.0, 30.0])
# Nelson-Siegel curve sweep: level, slope, curvature (tau fixed)
NS_B0 = np.array([-0.01, 0.0, 0.02, 0.04, 0.08])
NS_B1 = np.array([-0.03, 0.0, 0.03])
NS_B2 = np.array([-0.03, 0.0, 0.03])
NS_TAU = 2.0
INTERPS = ("linear", "spline")

THR_ABS = 1.0                              # primary filter: |A_k| * 1bp >= THR_ABS (ccy / bp)
THR_ABS_GRID = [0.0, 1e-6, 1e-3, 1e-1, 1.0, 10.0, 100.0, 1e3]
THR_REL_GRID = [0.0, 1e-6, 1e-4, 1e-3, 1e-2, 5e-2, 1e-1]   # |A_k| >= alpha * |sum_k A_k|

OUT = pathlib.Path(__file__).resolve().parent / "out"


# ----------------------------------------------------------------------------- model
def ns_curve(b0, b1, b2, tau, t):
    x = t / tau
    l1 = (1.0 - np.exp(-x)) / x
    return b0 + b1 * l1 + b2 * (l1 - np.exp(-x))


def interp_weights(t: np.ndarray, interp: str) -> np.ndarray:
    """W[i, k] = d r(t_i) / d r_k, flat extrapolation."""
    tc = np.clip(t, TENORS[0], TENORS[-1])
    eye = np.eye(K)
    if interp == "linear":
        return np.stack([np.interp(tc, TENORS, eye[:, k]) for k in range(K)], axis=1)
    if interp == "spline":
        W = CubicSpline(TENORS, eye, bc_type="natural", axis=0)(tc)
        W[np.abs(W) < 1e-12] = 0.0        # exact zeros at knots (O(1e-17) residue otherwise)
        return W
    raise ValueError(interp)


def schedule(T: float, f: int) -> np.ndarray:
    """Cash-flow times (years from today), backward from maturity, front stub allowed."""
    n = int(np.floor(T * f + 1e-9))
    t = T - np.arange(n, -1, -1) / f
    return t[t > 1e-9]


def build_curves():
    grid = np.array(list(itertools.product(NS_B0, NS_B1, NS_B2)))
    R = np.stack([ns_curve(*g, NS_TAU, TENORS) for g in grid])   # (n_curves, K)
    return grid, R


# ----------------------------------------------------------------------------- engine
def run():
    curve_par, R = build_curves()
    nC = R.shape[0]
    cn = np.array(list(itertools.product(COUPONS, NOTIONALS)))  # (m, 2)
    m = cn.shape[0]
    Rup = R[:, None, :] + H * np.eye(K)[None]                   # (nC, K, K) bumped node vectors
    Rdn = R[:, None, :] - H * np.eye(K)[None]

    cols = {k: [] for k in ("interp", "freq", "mat", "cpn", "notional", "curve", "b0", "b1", "b2",
                            "node", "tenor", "price", "A", "Agross", "FD", "CD", "G", "L", "par01",
                            "max_tw", "n_cf_on_support")}
    for interp_id, interp in enumerate(INTERPS):
        for f, T in itertools.product(FREQS, MATURITIES):
            t = schedule(T, f)
            W = interp_weights(t, interp)                         # (ncf, K)
            ncf = t.size
            CF = np.zeros((ncf, m))
            CF[:] = cn[:, 1] * cn[:, 0] / f
            CF[-1] += cn[:, 1]

            # full revaluation on the base and on each bumped curve (re-interpolated)
            DF0 = np.exp(-(R @ W.T) * t)                          # (nC, ncf)
            DFu = np.exp(-(Rup @ W.T) * t)                        # (nC, K, ncf)
            DFd = np.exp(-(Rdn @ W.T) * t)
            P0 = DF0 @ CF                                         # (nC, m)
            FD = (DFu @ CF - P0[:, None, :]) / H                  # (nC, K, m)
            CD = (DFu @ CF - DFd @ CF) / (2 * H)

            tW = (t[:, None] * W).T                               # (K, ncf)
            A = -(DF0[:, None, :] * tW[None]) @ CF
            Agross = (DF0[:, None, :] * np.abs(tW)[None]) @ np.abs(CF)   # sum_i |CF DF t w|
            G = (DF0[:, None, :] * (tW ** 2)[None]) @ CF
            L = (DF0[:, None, :] * (tW ** 3)[None]) @ CF
            par01 = A.sum(axis=1)                                 # parallel sensitivity (nC, m)
            max_tw = np.max(np.abs(tW), axis=1)                   # (K,)
            nsup = (np.abs(W) > 0).sum(axis=0)                    # (K,)

            shape = (nC, K, m)
            ci, ki, mi = (a.ravel() for a in np.indices(shape))
            n = ci.size
            cols["interp"].append(np.full(n, interp_id, np.int8))
            cols["freq"].append(np.full(n, f, np.int8))
            cols["mat"].append(np.full(n, T))
            cols["cpn"].append(cn[mi, 0])
            cols["notional"].append(cn[mi, 1])
            cols["curve"].append(ci.astype(np.int16))
            cols["b0"].append(curve_par[ci, 0])
            cols["b1"].append(curve_par[ci, 1])
            cols["b2"].append(curve_par[ci, 2])
            cols["node"].append(ki.astype(np.int8))
            cols["tenor"].append(TENORS[ki])
            cols["price"].append(np.broadcast_to(P0[:, None, :], shape).ravel())
            cols["A"].append(A.ravel())
            cols["Agross"].append(Agross.ravel())
            cols["FD"].append(FD.ravel())
            cols["CD"].append(CD.ravel())
            cols["G"].append(G.ravel())
            cols["L"].append(L.ravel())
            cols["par01"].append(np.broadcast_to(par01[:, None, :], shape).ravel())
            cols["max_tw"].append(max_tw[ki])
            cols["n_cf_on_support"].append(nsup[ki].astype(np.int16))
    return {k: np.concatenate(v) for k, v in cols.items()}


# ----------------------------------------------------------------------------- analysis helpers
def eta2(y, groups):
    """Main-effect share of variance: Var(E[y|g]) / Var(y)."""
    _, inv, cnt = np.unique(groups, return_inverse=True, return_counts=True)
    means = np.bincount(inv, weights=y) / cnt
    tot = np.sum((y - y.mean()) ** 2)
    return np.sum(cnt * (means - y.mean()) ** 2) / tot if tot > 0 else np.nan


def group_table(keys, eps, fmt_key=lambda k: f"{k:g}"):
    rows = []
    for k in np.unique(keys):
        e = eps[keys == k]
        rows.append((fmt_key(k), e.size, np.max(np.abs(e)), np.mean(e), np.min(e), np.max(e),
                     np.mean(e < 0)))
    return rows


def md_table(header, rows, fmts):
    out = ["| " + " | ".join(header) + " |", "|" + "---|" * len(header)]
    for r in rows:
        out.append("| " + " | ".join(f.format(v) if isinstance(f, str) else f(v)
                                     for f, v in zip(fmts, r)) + " |")
    return "\n".join(out)


# ----------------------------------------------------------------------------- report
def analyse(d):
    lines = []
    w = lines.append
    A, FD, CD, G, L = d["A"], d["FD"], d["CD"], d["G"], d["L"]
    N = d["notional"]
    nz = A != 0.0
    eps = np.full(A.shape, np.nan)
    eps[nz] = (FD[nz] - A[nz]) / A[nz]
    eps1 = np.full(A.shape, np.nan)                       # leading-order prediction
    eps1[nz] = 0.5 * H * G[nz] / A[nz]
    eps2 = np.full(A.shape, np.nan)                       # 2nd-order prediction
    eps2[nz] = (0.5 * H * G[nz] - H ** 2 / 6 * L[nz]) / A[nz]
    pv01 = np.abs(A) * H
    keep_abs = pv01 >= THR_ABS

    w("# Analytical vs 1bp forward-difference node sensitivities (FRTB GIRR grid)\n")
    w(f"- Observations (bond x curve x node): **{A.size:,}**; bonds x curves: "
      f"{A.size // K:,}; exactly-zero analytic sensitivities (node not touched): {np.sum(~nz):,}")
    w(f"- Bump h = {H:g}; relative error eps = (FD - A)/A; primary filter |A|*1bp >= {THR_ABS:g} ccy")
    w(f"- Sweep: notional {NOTIONALS.tolist()}, coupon {COUPONS.tolist()}, freq {FREQS.tolist()}, "
      f"{MATURITIES.size} maturities in [{MATURITIES.min()}, {MATURITIES.max()}], "
      f"{len(NS_B0) * len(NS_B1) * len(NS_B2)} Nelson-Siegel curves "
      f"(b0 {NS_B0.tolist()}, b1 {NS_B1.tolist()}, b2 {NS_B2.tolist()}, tau {NS_TAU}); "
      f"node zero rates span [{build_curves()[1].min():.4f}, {build_curves()[1].max():.4f}]\n")

    # FD == 0 iff A == 0 ?
    w(f"- FD exactly zero where A == 0: {np.all(FD[~nz] == 0.0)}\n")

    # -------- 1. headline
    w("## 1. Maximum relative error (primary filter)\n")
    rows = []
    for i, name in enumerate(INTERPS):
        sel = keep_abs & (d["interp"] == i)
        e = eps[sel]
        j = np.argmax(np.abs(e))
        idx = np.flatnonzero(sel)[j]
        rows.append((name, sel.sum(), np.max(np.abs(e)), np.mean(np.abs(e)), np.quantile(np.abs(e), 0.99),
                     f"T={d['mat'][idx]:g}, c={d['cpn'][idx]:g}, f={d['freq'][idx]}, N={d['notional'][idx]:.0e}, "
                     f"node={d['tenor'][idx]:g}y, b=({d['b0'][idx]:g},{d['b1'][idx]:g},{d['b2'][idx]:g}), "
                     f"A*1bp={A[idx] * H:.4g}, A/par={A[idx] / d['par01'][idx]:.2e}"))
    w(md_table(["interp", "n kept", "max abs eps", "mean abs eps", "q99 abs eps", "argmax"], rows,
               ["{}", "{:,}", "{:.4e}", "{:.4e}", "{:.4e}", "{}"]))
    w("")

    # -------- 2. sign structure
    w("## 2. Sign structure\n")
    rows = []
    for i, name in enumerate(INTERPS):
        for s, sname in ((1, "long"), (-1, "short")):
            sel = keep_abs & (d["interp"] == i) & (np.sign(N) == s)
            a = A[sel]
            err = FD[sel] - a
            rows.append((name, sname, sel.sum(), np.mean(a > 0), np.mean(np.sign(err) == s),
                         np.mean(eps[sel] < 0), np.mean(np.abs(FD[sel]) < np.abs(a))))
    w(md_table(["interp", "position", "n", "share A>0", "share sign(FD-A)=sign(N)", "share eps<0",
                "share |FD|<|A|"], rows, ["{}", "{}", "{:,}", "{:.4f}", "{:.4f}", "{:.4f}", "{:.4f}"]))
    exc = keep_abs & (np.sign(FD - A) != np.sign(N))
    if exc.any():
        w(f"\nExceptions to sign(FD-A)=sign(N): {exc.sum():,}. Exact identity FD-A = sum CF DF (e^-x - 1 + x)/h "
          f"forbids them, so they must be roundoff: max |eps| among them = {np.nanmax(np.abs(eps[exc])):.2e}, "
          f"max |FD-A| / (u|P|/h) = {np.max(np.abs(FD[exc] - A[exc]) / (U * np.abs(d['price'][exc]) / H)):.1f} "
          f"(u = unit roundoff).")
    w("\nTheory: G_k = sum CF DF t^2 w^2 has the sign of N for any interpolation, so FD - A ~ (h/2) G_k "
      "has the sign of the position; eps has the sign of N*A, i.e. eps < 0 wherever the node delta has "
      "the 'natural' sign (long bond, A<0) and eps > 0 at nodes where interpolation flips it.\n")

    # -------- 3. error decomposition
    w("## 3. Error decomposition: exact vs Taylor prediction\n")
    rows = []
    for i, name in enumerate(INTERPS):
        sel = keep_abs & (d["interp"] == i)
        r1 = np.abs(eps[sel] - eps1[sel])
        r2 = np.abs(eps[sel] - eps2[sel])
        rows.append((name, np.max(r1), np.max(r1 / np.abs(eps[sel])), np.max(r2)))
    w(md_table(["interp", "max |eps - (h/2)G/A|", "max rel. residual of 1st order", "max |eps - 2nd order|"],
               rows, ["{}", "{:.3e}", "{:.3e}", "{:.3e}"]))
    w("\nThe leading term (h/2) G_k/A_k explains eps to O(h t); the 2nd-order term closes it to "
      "roundoff. So eps is a deterministic, closed-form function of the cash-flow/weight profile -- "
      "it is truncation error, not noise.\n")

    # roundoff check: central difference
    rows = []
    for i, name in enumerate(INTERPS):
        sel = keep_abs & (d["interp"] == i)
        ec = (CD[sel] - A[sel]) / A[sel]
        rows.append((name, np.max(np.abs(ec)), np.max(np.abs(eps[sel]))))
    w("Reference, central difference (same h):\n")
    w(md_table(["interp", "max |eps_central|", "max |eps_forward|"], rows, ["{}", "{:.3e}", "{:.3e}"]))
    w("")

    # -------- 4. linear interp bound
    w("## 4. Linear interpolation: closed-form bound\n")
    w("With w_ik in [0,1] and CF_i > 0: eps_k = -sum_i q_i psi(h t_i w_ik), q_i ∝ CF_i DF_i t_i w_ik >= 0, "
      "psi(x) = (e^{-x} - 1 + x)/x in [0, x/2]. Hence -(h/2) max_i t_i w_ik <= eps_k <= 0 exactly, and on the "
      "FRTB grid max_t t w_k(t) = T_k (T_{k+1} <= 2 T_k everywhere), so |eps_k| <= h T_k / 2.\n")
    rows = []
    sel_lin = nz & (d["interp"] == 0)
    rho = np.full(A.shape, np.inf)                        # roundoff scale of eps: u|P| / (h|A|)
    rho[nz] = U * np.abs(d["price"][nz]) / (H * np.abs(A[nz]))
    for k in range(K):
        sel = sel_lin & (d["node"] == k)
        e = eps[sel]
        bound = 0.5 * H * TENORS[k]
        excess = np.abs(e) - bound
        rows.append((TENORS[k], sel.sum(), np.max(np.abs(e)), bound, np.max(excess),
                     np.max(excess / rho[sel]), np.max(e)))
    w(md_table(["node", "n (all, unfiltered)", "max |eps|", "h T_k / 2", "max(|eps| - bound)",
                "max excess / roundoff scale", "max eps"], rows,
               ["{:g}", "{:,}", "{:.6e}", "{:.6e}", "{:+.1e}",
                lambda v: f"{v:.1f}" if v > 0 else "below bound", "{:.2e}"]))
    w("\nAny positive excess is O(1) in units of the roundoff scale u|P|/(h|A|) (u = 2^-53), i.e. the bound "
      "holds to machine precision. The bound is attained by a cash flow sitting exactly on the node "
      "(zero-coupon bond maturing at T_k): eps = -(e^{-hT_k} - 1 + hT_k)/(hT_k) ~ -hT_k/2 + (hT_k)^2/6.\n")

    # -------- 4b. general bound with cancellation index
    w("## 4b. Any interpolation: bound via the cancellation index\n")
    w("kappa_k = sum_i |CF_i DF_i t_i w_ik| / |A_k| >= 1 (=1 iff no sign change in w_ik over the bond's cash flows). "
      "To first order |eps_k| <= (h/2) max_i t_i|w_ik| * kappa_k. With local, non-negative weights kappa = 1 and "
      "the error is O(h T); with non-local weights the node delta can be a near-cancelling sum and the "
      "relative error is amplified by kappa while the absolute error stays O(h G).\n")
    kappa = np.full(A.shape, np.nan)
    kappa[nz] = d["Agross"][nz] / np.abs(A[nz])
    rows = []
    for i, name in enumerate(INTERPS):
        sel = keep_abs & (d["interp"] == i)
        trunc = sel & (np.abs(eps) > 1e3 * rho)           # truncation-dominated (not roundoff-level)
        bnd = 0.5 * H * d["max_tw"][trunc] * kappa[trunc]
        rows.append((name, np.max(kappa[sel]), np.mean(kappa[sel] > 1 + 1e-12), (sel & ~trunc).sum(),
                     np.max(np.abs(eps[trunc]) / bnd), np.corrcoef(np.log(np.abs(eps[trunc])), np.log(bnd))[0, 1]))
    w(md_table(["interp", "max kappa", "share kappa>1", "n roundoff-level (|eps| < 1e3 u|P|/(h|A|))",
                "max |eps| / bound (rest)", "corr(log|eps|, log bound)"], rows,
               ["{}", "{:.3e}", "{:.3f}", "{:,}", "{:.4f}", "{:.3f}"]))
    w("\nRoundoff-level observations are tiny node weights (|eps| ~ 1e-8): FD there is noise at the level of "
      "u|P|/h, irrelevant in magnitude. Excess of the ratio above 1 is the O(h t) second-order term.\n")

    # -------- 5. per-dimension tables (primary filter)
    keys = {
        "node": (d["tenor"], lambda k: f"{k:g}y"),
        "maturity": (d["mat"], lambda k: f"{k:g}"),
        "coupon": (d["cpn"], lambda k: f"{k:.3f}"),
        "freq": (d["freq"], lambda k: f"{k}"),
        "notional": (N, lambda k: f"{k:.0e}"),
        "NS level b0": (d["b0"], lambda k: f"{k:+.3f}"),
        "NS slope b1": (d["b1"], lambda k: f"{k:+.3f}"),
        "NS curv b2": (d["b2"], lambda k: f"{k:+.3f}"),
    }
    for i, name in enumerate(INTERPS):
        sel = keep_abs & (d["interp"] == i)
        w(f"## 5{'ab'[i]}. Dependence on each dimension -- {name} (primary filter, n={sel.sum():,})\n")
        e = eps[sel]
        for kname, (kv, fk) in keys.items():
            w(f"**{kname}**\n")
            w(md_table([kname, "n", "max abs eps", "mean eps", "min eps", "max eps", "share eps<0"],
                       group_table(kv[sel], e, fk),
                       ["{}", "{:,}", "{:.3e}", "{:+.3e}", "{:+.3e}", "{:+.3e}", "{:.3f}"]))
            w("")

    # -------- 6. variance decomposition
    w("## 6. Main-effect variance shares eta^2 = Var(E[eps|factor]) / Var(eps)\n")
    w("Computed on the primary-filtered sample. For 'spline' also on a robust subsample "
      "(|A_k| >= 1% of |parallel PV01|) to avoid domination by cancellation outliers.\n")
    rows = []
    rel_keep = np.abs(A) >= 1e-2 * np.abs(d["par01"])
    samples = [("linear", keep_abs & (d["interp"] == 0)),
               ("spline", keep_abs & (d["interp"] == 1)),
               ("spline, robust", keep_abs & rel_keep & (d["interp"] == 1))]
    for name, sel in samples:
        e = eps[sel]
        rows.append([name] + [eta2(e, kv[sel]) for kv, _ in keys.values()])
    w(md_table(["sample"] + list(keys), rows, ["{}"] + ["{:.3f}"] * len(keys)))
    w("")
    # -------- 6b. conditional (ceteris paribus) spread
    w("## 6b. Ceteris-paribus variability\n")
    w("For each factor F: group observations that agree on every other dimension (interp, freq, maturity, "
      "coupon, notional, curve b0/b1/b2, node), compute range(eps) within the group as F alone moves. "
      "Sample: |A_k| >= 1% |par01| (notional-invariant filter). Reported as range relative to the group's "
      "mean |eps| (median / 95% / max over groups) and the share of groups where eps changes sign.\n")
    idx = {
        "interp": d["interp"].astype(np.int64),
        "freq": np.searchsorted(FREQS, d["freq"]).astype(np.int64),
        "maturity": np.searchsorted(MATURITIES, d["mat"]).astype(np.int64),
        "coupon": np.searchsorted(COUPONS, d["cpn"]).astype(np.int64),
        "notional": np.searchsorted(NOTIONALS, d["notional"]).astype(np.int64),
        "NS level b0": np.searchsorted(NS_B0, d["b0"]).astype(np.int64),
        "NS slope b1": np.searchsorted(NS_B1, d["b1"]).astype(np.int64),
        "NS curv b2": np.searchsorted(NS_B2, d["b2"]).astype(np.int64),
        "node": d["node"].astype(np.int64),
    }
    dims = {k: int(v.max()) + 1 for k, v in idx.items()}
    base = nz & (np.abs(A) >= 1e-2 * np.abs(d["par01"]))
    rows = []
    for i, name in enumerate(INTERPS):
        for F in ["notional", "coupon", "freq", "NS level b0", "NS slope b1", "NS curv b2", "maturity", "node"]:
            sel = base & (d["interp"] == i)
            others = [k for k in idx if k != F]
            gid = np.ravel_multi_index(tuple(idx[k][sel] for k in others), tuple(dims[k] for k in others))
            _, inv, cnt = np.unique(gid, return_inverse=True, return_counts=True)
            e = eps[sel]
            g = inv.max() + 1
            emax = np.full(g, -np.inf); emin = np.full(g, np.inf)
            np.maximum.at(emax, inv, e); np.minimum.at(emin, inv, e)
            mabs = np.bincount(inv, weights=np.abs(e)) / cnt
            ok = cnt >= 2
            rr = (emax - emin)[ok] / mabs[ok]
            rows.append((name, F, ok.sum(), np.median(rr), np.quantile(rr, 0.95), np.max(rr),
                         np.mean((emax[ok] > 0) & (emin[ok] < 0))))
    w(md_table(["interp", "factor moved", "groups", "median range/mean|eps|", "q95", "max", "share sign change"],
               rows, ["{}", "{}", "{:,}", "{:.2e}", "{:.2e}", "{:.2e}", "{:.3f}"]))
    w("\nNotional row: range is pure roundoff (eps is homogeneous of degree 0 in N, incl. its sign). "
      "Any notional effect on max/threshold statistics is a selection effect of the absolute filter.\n")

    # -------- 7. threshold sensitivity
    w("## 7. Max |eps| vs filter choice\n")
    rows = []
    for thr in THR_ABS_GRID:
        r = [f"abs >= {thr:g}"]
        for i in range(len(INTERPS)):
            sel = (pv01 >= thr) & nz & (d["interp"] == i)
            r += [sel.sum(), np.max(np.abs(eps[sel]))]
        rows.append(r)
    for a in THR_REL_GRID:
        r = [f"rel >= {a:g} x |par01|"]
        for i in range(len(INTERPS)):
            sel = (np.abs(A) >= a * np.abs(d["par01"])) & nz & (d["interp"] == i)
            r += [sel.sum(), np.max(np.abs(eps[sel]))]
        rows.append(r)
    w(md_table(["filter", "n linear", "max|eps| linear", "n spline", "max|eps| spline"], rows,
               ["{}", "{:,}", "{:.3e}", "{:,}", "{:.3e}"]))
    w("")

    # -------- 8. spline: where do the large errors come from
    w("## 8. Spline: anatomy of large relative errors\n")
    sel = keep_abs & (d["interp"] == 1)
    ratio = np.abs(A[sel] / d["par01"][sel])
    e = np.abs(eps[sel])
    # cancellation index: sum |CF DF t w| / |sum CF DF t w| not stored; use G/(|A| * max_tw) proxy instead
    bins = [0, 1e-6, 1e-4, 1e-3, 1e-2, 1e-1, 1, np.inf]
    rows = []
    for lo, hi in zip(bins[:-1], bins[1:]):
        b = (ratio >= lo) & (ratio < hi)
        if b.any():
            rows.append((f"[{lo:g}, {hi:g})", b.sum(), np.max(e[b]), np.median(e[b]),
                         np.mean(eps[sel][b] > 0) if True else 0))
    w(md_table(["|A_k| / |par01|", "n", "max |eps|", "median |eps|", "share eps>0"], rows,
               ["{}", "{:,}", "{:.3e}", "{:.3e}", "{:.3f}"]))
    w("")
    k_sel = kappa[sel]
    rows = []
    kb = [1, 1 + 1e-12, 1.5, 3, 10, 100, 1e3, np.inf]
    for lo, hi in zip(kb[:-1], kb[1:]):
        b = (k_sel >= lo) & (k_sel < hi)
        if b.any():
            lab = "1 (no cancellation)" if hi == 1 + 1e-12 else f"[{lo:g}, {hi:g})".replace("[1, ", "(1, ")
            rows.append((lab, b.sum(), np.max(e[b]), np.median(e[b]), np.median(ratio[b])))
    w(md_table(["kappa", "n", "max |eps|", "median |eps|", "median |A_k|/|par01|"], rows,
               ["{}", "{:,}", "{:.3e}", "{:.3e}", "{:.2e}"]))
    w("\nShare of long-bond node deltas with 'wrong' (positive) sign under spline, primary filter: "
      f"{np.mean(A[sel & (N > 0)] > 0):.3f}")
    w("")
    return "\n".join(lines), eps, kappa


# ----------------------------------------------------------------------------- plots
def plots(d, eps, kappa):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    c1, c2, ink, ink2 = "#257de0", "#f47230", "#191919", "#666666"
    plt.rcParams.update({"axes.edgecolor": ink2, "axes.labelcolor": ink, "xtick.color": ink2,
                         "ytick.color": ink2, "axes.spines.top": False, "axes.spines.right": False,
                         "axes.grid": True, "grid.color": "#e6e6e6", "grid.linewidth": 0.6, "font.size": 9})
    A = d["A"]
    keep = (np.abs(A) * H >= THR_ABS) & (A != 0)
    rng = np.random.default_rng(0)

    # Fig 1: eps by node, both interps
    fig, axes = plt.subplots(1, 2, figsize=(11, 4), dpi=150)
    for i, (ax, col) in enumerate(zip(axes, (c1, c2))):
        sel = keep & (d["interp"] == i)
        x = d["node"][sel] + rng.uniform(-0.3, 0.3, sel.sum())
        y = eps[sel] * 1e4
        ax.scatter(x, y, s=1, alpha=0.08, color=col, rasterized=True, linewidths=0)
        ax.scatter(np.arange(K), -0.5 * H * TENORS * 1e4, marker="_", s=400, color=ink, lw=2,
                   label="bound -h T_k / 2 (linear)")
        ax.set_xticks(np.arange(K), [f"{t:g}" for t in TENORS])
        ax.set_xlabel("node tenor (y)")
        ax.set_ylabel("relative error eps (bp of A)")
        ax.set_title(f"{INTERPS[i]} interpolation", color=ink, loc="left")
        if i == 1:
            ax.set_yscale("symlog", linthresh=1.0)
        ax.legend(frameon=False, loc="lower left")
    fig.suptitle(f"FD(1bp) vs analytic node delta, |A|·1bp ≥ {THR_ABS:g}", color=ink, x=0.01, ha="left")
    fig.tight_layout()
    fig.savefig(OUT / "eps_by_node.png")
    plt.close(fig)

    # Fig 2: max |eps| heatmap maturity x node
    fig, axes = plt.subplots(1, 2, figsize=(11, 4.5), dpi=150)
    for i, ax in enumerate(axes):
        sel = keep & (d["interp"] == i)
        M = np.full((MATURITIES.size, K), np.nan)
        mi = np.searchsorted(MATURITIES, d["mat"][sel])
        ki = d["node"][sel].astype(int)
        flat = np.full(MATURITIES.size * K, -np.inf)
        np.maximum.at(flat, mi * K + ki, np.abs(eps[sel]) * 1e4)
        M = flat.reshape(MATURITIES.size, K)
        M[~np.isfinite(M)] = np.nan
        im = ax.imshow(np.log10(M), aspect="auto", cmap="Blues", origin="lower")
        ax.set_xticks(np.arange(K), [f"{t:g}" for t in TENORS])
        ax.set_yticks(np.arange(MATURITIES.size), [f"{t:g}" for t in MATURITIES])
        ax.set_xlabel("node tenor (y)")
        ax.set_ylabel("bond maturity (y)")
        ax.grid(False)
        ax.set_title(f"{INTERPS[i]}: log10 max |eps| (bp)", color=ink, loc="left")
        fig.colorbar(im, ax=ax, shrink=0.85)
    fig.tight_layout()
    fig.savefig(OUT / "max_eps_heatmap.png")
    plt.close(fig)

    # Fig 3: max |eps| vs threshold
    fig, axes = plt.subplots(1, 2, figsize=(11, 3.8), dpi=150)
    pv01 = np.abs(A) * H
    thr_abs = np.logspace(-8, 3, 45)
    alph = np.logspace(-8, -0.5, 45)
    for i, col in enumerate((c1, c2)):
        si = (d["interp"] == i) & (A != 0)
        axes[0].plot(thr_abs, [np.max(np.abs(eps[si & (pv01 >= t)])) * 1e4 for t in thr_abs], color=col,
                     lw=2, label=INTERPS[i])
        axes[1].plot(alph, [np.max(np.abs(eps[si & (np.abs(A) >= a * np.abs(d["par01"]))])) * 1e4
                            for a in alph], color=col, lw=2, label=INTERPS[i])
    for ax, xl in zip(axes, ("absolute threshold on |A|·1bp (ccy)", "relative threshold |A_k| / |par01|")):
        ax.set_xscale("log")
        ax.set_yscale("log")
        ax.set_xlabel(xl)
        ax.set_ylabel("max |eps| (bp)")
        ax.legend(frameon=False)
    fig.tight_layout()
    fig.savefig(OUT / "max_eps_vs_threshold.png")
    plt.close(fig)

    # Fig 4: |eps| vs first-order bound (h/2) max t|w| kappa
    fig, ax = plt.subplots(figsize=(6, 4.5), dpi=150)
    rho = U * np.abs(d["price"]) / (H * np.abs(np.where(A == 0, np.nan, A)))
    for i, col in ((1, c2), (0, c1)):                     # linear drawn on top
        sel = keep & (d["interp"] == i) & (np.abs(eps) > 1e3 * rho)
        bnd = 0.5 * H * d["max_tw"][sel] * kappa[sel] * 1e4
        ax.scatter(bnd, np.abs(eps[sel]) * 1e4, s=1, alpha=0.1, color=col, rasterized=True, linewidths=0,
                   label=INTERPS[i])
    lim = np.array([1e-5, 1e4])
    ax.plot(lim, lim, color=ink, lw=1.2, label="|eps| = bound")
    ax.set_xscale("log"); ax.set_yscale("log")
    ax.set_xlim(lim); ax.set_ylim(1e-5, 1e4)
    ax.set_xlabel("(h/2) · max t|w| · kappa   (bp)")
    ax.set_ylabel("|eps| (bp)")
    ax.set_title("truncation-dominated observations, |A|·1bp ≥ %g" % THR_ABS, color=ink, loc="left")
    ax.legend(frameon=False, markerscale=8, loc="upper left")
    fig.tight_layout()
    fig.savefig(OUT / "eps_vs_kappa_bound.png")
    plt.close(fig)


# ----------------------------------------------------------------------------- main
def main():
    OUT.mkdir(exist_ok=True)
    t0 = time.perf_counter()
    d = run()
    t1 = time.perf_counter()
    report, eps, kappa = analyse(d)
    d["eps"] = eps
    d["kappa"] = kappa
    pq.write_table(pa.table(d), OUT / "observations.parquet", compression="zstd")
    plots(d, eps, kappa)
    t2 = time.perf_counter()
    report += f"\n_Runtime: engine {t1 - t0:.2f}s, analysis+IO {t2 - t1:.2f}s._\n"
    (OUT / "report.md").write_text(report)
    print(report)


if __name__ == "__main__":
    main()
