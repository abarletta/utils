"""
Analytic vs 1bp forward-difference sensitivities computed on a pricing curve with RANDOM pillars
(not on the FRTB grid), then mapped to the FRTB SA GIRR tenors.

Everything is LINEAR interpolation with LINEAR extrapolation: every target point is a combination of at
most two nodes (the bracketing pair, or the two end nodes outside the range).

Pricing
-------
Zero curve on pillars tau_1 < ... < tau_n, continuous compounding:
  r(t) = sum_j w_j(t) r_j,  w = linear inter/extrapolation weights (two nonzero entries; outside
  [tau_1, tau_n] one weight > 1 and one < 0).            [--curve-extrap flat: clamp instead]
Bond (single product): P = sum_i CF_i exp(-r(t_i) t_i).
Pillar sensitivities: A_j = -sum_i CF_i DF_i t_i w_ij (analytic), F_j = [P(r + h e_j) - P(r)]/h, h = 1bp.

Mapping to the FRTB tenors T_k (the same linear map M applied to A and F):
  'alloc'  : s_k = sum_j M_kj s_j, M_kj = linear weight of node k for target point tau_j (each pillar delta
             split onto the two FRTB nodes bracketing it, or the two end nodes if outside [0.25, 30]);
             PV01-preserving (column sums = 1).
  'interp' : s_k = linear inter/extrapolation of the profile {(tau_j, s_j)} at T_k (two pillars per FRTB
             tenor); row sums = 1, NOT PV01-preserving.
  'grid'   : baseline, pillars = FRTB grid, M = I.

Error metric: e_k = 100 * (F_k / A_k - 1) [%], benchmark = analytic.
Exact: F_k - A_k = sum_j M_kj sum_i CF DF (e^{-x_ij} - 1 + x_ij)/h, x_ij = h t_i w_ij
       ~ (h/2) sum_j M_kj G_j,  G_j = sum_i CF DF t_i^2 w_ij^2 (sign of N for every j).
With all weights in [0, 1] (curve and mapping) e_k is a convex combination of cash-flow errors and
|e_k| <= 100 h T/2. Weights outside [0, 1] (extrapolation, either in the curve or in the mapping) create
+/- mixtures in A_k, which can nearly cancel while the error term does not.

Notional: e is exactly homogeneous of degree 0 in N (fd_vs_analytic.py), so only N = +-1e6 is computed;
the absolute threshold is quoted per 1mm notional.
"""
from __future__ import annotations

import argparse
import itertools
import pathlib
import time

import numpy as np
import pyarrow as pa
import pyarrow.parquet as pq

# ----------------------------------------------------------------------------- config
TENORS = np.array([0.25, 0.5, 1.0, 2.0, 3.0, 5.0, 10.0, 15.0, 20.0, 30.0])
K = TENORS.size
H = 1e-4
U = 2.0 ** -53

NOTIONALS = np.array([-1e6, 1e6])
COUPONS = np.array([0.0, 0.01, 0.025, 0.05, 0.08, 0.12])
FREQS = np.array([1, 2])
MATURITIES = np.array([0.25, 0.4, 0.5, 0.75, 1.0, 1.3, 2.0, 2.7, 3.0, 4.0, 5.0,
                       6.5, 7.0, 8.3, 10.0, 12.0, 15.0, 17.5, 20.0, 25.0, 30.0])
NS_B0 = np.array([-0.01, 0.0, 0.02, 0.04, 0.08])
NS_B1 = np.array([-0.03, 0.0, 0.03])
NS_B2 = np.array([-0.03, 0.0, 0.03])
NS_TAU = 2.0
MAPPINGS = ("grid", "alloc", "interp")
N_PILLAR_SETS = 16
GAP_GROWTH = (1.0, 2.5)  # successive gap ratio range: gaps non-decreasing in tenor (realistic curve layouts)
SEED = 20261201

THR_ABS = 1.0           # primary filter: |A_k| * 1bp >= THR_ABS ccy per 1mm notional
THR_REL_GRID = [1e-4, 1e-3, 1e-2, 2e-2, 5e-2, 1e-1, 2e-1]

CURVE_EXTRAP = "linear"  # overridden by --curve-extrap
OUT = pathlib.Path(__file__).resolve().parent / "out_mapped"

LABEL = {"grid": "FRTB-grid pillars (no mapping)", "alloc": "random pillars → allocation",
         "interp": "random pillars → value interpolation", "pillar": "random pillars, before mapping"}


# ----------------------------------------------------------------------------- building blocks
def ns_curve(b0, b1, b2, tau, t):
    x = t / tau
    l1 = (1.0 - np.exp(-x)) / x
    return b0 + b1 * l1 + b2 * (l1 - np.exp(-x))


def lin_weights(x, knots):
    """L[i, j]: linear weights of target x_i on knots; two nonzeros per row; LINEAR extrapolation."""
    x = np.atleast_1d(x)
    a = np.clip(np.searchsorted(knots, x, side="right") - 1, 0, knots.size - 2)
    u = (x - knots[a]) / (knots[a + 1] - knots[a])
    L = np.zeros((x.size, knots.size))
    r = np.arange(x.size)
    L[r, a] = 1.0 - u
    L[r, a + 1] += u
    return L


def curve_weights(t, pillars):
    """W[i, j] = d r(t_i) / d r_j."""
    if CURVE_EXTRAP == "flat":
        t = np.clip(t, pillars[0], pillars[-1])
    return lin_weights(t, pillars)


def mapping_matrix(pillars, mapping):
    """M[k, j]: FRTB node k <- pillar j."""
    if mapping == "grid":
        return np.eye(K)
    if mapping == "alloc":
        return lin_weights(pillars, TENORS).T
    if mapping == "interp":
        return lin_weights(TENORS, pillars)
    raise ValueError(mapping)


def outside(M):
    return np.any(M < -1e-12, axis=1) | np.any(M > 1 + 1e-12, axis=1)


def schedule(T, f):
    n = int(np.floor(T * f + 1e-9))
    t = T - np.arange(n, -1, -1) / f
    return t[t > 1e-9]


def random_pillar_sets(rng, n_sets):
    """First pillar lo ~ logU[0.05, 0.6], target end hi ~ logU[12, 50]: some sets are narrower than the
    FRTB grid / the bond maturities (extrapolation in the curve and in 'interp'), some wider ('alloc').
    Gaps g_{j+1} = g_j r, r ~ logU[GAP_GROWTH] (non-decreasing, as in real curves: a tiny last gap would
    make linear extrapolation weights explode, w = 1 + (t - tau_n)/(tau_n - tau_{n-1})).
    No pillar within 1% of an FRTB tenor; 5..20 pillars."""
    sets = []
    while len(sets) < n_sets:
        lo = np.exp(rng.uniform(np.log(0.05), np.log(0.6)))
        hi = np.exp(rng.uniform(np.log(12.0), np.log(50.0)))
        g = lo * np.exp(rng.uniform(np.log(0.5), np.log(3.0)))
        p = [lo]
        while p[-1] < hi and len(p) < 20:
            p.append(p[-1] + g)
            g *= np.exp(rng.uniform(*np.log(GAP_GROWTH)))
        p = np.array(p)
        if p.size < 5 or p[-1] < 12.0:
            continue
        if np.min(np.abs(p[:, None] - TENORS[None]) / TENORS[None]) < 0.01:
            continue
        sets.append(np.round(p, 4))
    return sets


# ----------------------------------------------------------------------------- engine
def run():
    psets = random_pillar_sets(np.random.default_rng(SEED), N_PILLAR_SETS)
    curve_par = np.array(list(itertools.product(NS_B0, NS_B1, NS_B2)))
    nC = curve_par.shape[0]
    cn = np.array(list(itertools.product(COUPONS, NOTIONALS)))
    m = cn.shape[0]
    groups = [(-1, TENORS, ("grid",))] + [(s, p, ("alloc", "interp")) for s, p in enumerate(psets)]

    frt = {k: [] for k in ("mapping", "pset", "freq", "mat", "cpn", "notional", "curve", "b0", "b1", "b2",
                           "node", "tenor", "price", "A", "F", "C", "G", "gross", "par01", "maxtw",
                           "map_extrap", "curve_extrap", "curve_lev", "map_lev")}
    pil = {k: [] for k in ("pset", "A", "F", "par01", "notional", "curve_extrap")}

    for sid, pillars, maps in groups:
        n = pillars.size
        R = np.stack([ns_curve(*g, NS_TAU, pillars) for g in curve_par])          # (nC, n)
        Rup = R[:, None, :] + H * np.eye(n)[None]
        Rdn = R[:, None, :] - H * np.eye(n)[None]
        Ms = {mp: mapping_matrix(pillars, mp) for mp in maps}
        for f, T in itertools.product(FREQS, MATURITIES):
            t = schedule(T, f)
            W = curve_weights(t, pillars)                                         # (ncf, n), <= 2 nz / row
            cext = bool(t[0] < pillars[0] or t[-1] > pillars[-1]) and CURVE_EXTRAP == "linear"
            clev = float(np.max(np.abs(W)))                                       # curve extrapolation leverage
            CF = np.zeros((t.size, m))
            CF[:] = cn[:, 1] * cn[:, 0] / f
            CF[-1] += cn[:, 1]
            DF0 = np.exp(-(R @ W.T) * t)
            P0 = DF0 @ CF                                                         # (nC, m)
            Pu = np.exp(-(Rup @ W.T) * t) @ CF                                    # full reval, bumped pillar
            Pd = np.exp(-(Rdn @ W.T) * t) @ CF
            tW = (t[:, None] * W).T                                               # (n, ncf)
            pc = dict(A=-(DF0[:, None, :] * tW[None]) @ CF, F=(Pu - P0[:, None, :]) / H, C=(Pu - Pd) / (2 * H),
                      G=(DF0[:, None, :] * (tW ** 2)[None]) @ CF)
            gross = (DF0[:, None, :] * np.abs(tW)[None]) @ np.abs(CF)
            maxtw = np.max(np.abs(tW), axis=1)
            par01 = pc["A"].sum(axis=1)                                           # (nC, m)

            if sid >= 0:
                shp = pc["A"].shape
                pil["pset"].append(np.full(pc["A"].size, sid, np.int8))
                pil["A"].append(pc["A"].ravel())
                pil["F"].append(pc["F"].ravel())
                pil["par01"].append(np.broadcast_to(par01[:, None, :], shp).ravel())
                pil["notional"].append(np.broadcast_to(cn[None, None, :, 1], shp).ravel())
                pil["curve_extrap"].append(np.full(pc["A"].size, cext))

            for mp in maps:
                M = Ms[mp]
                mapped = {q: np.einsum("kj,cjm->ckm", M, pc[q]) for q in ("A", "F", "C", "G")}
                gross_k = np.einsum("kj,cjm->ckm", np.abs(M), gross)
                maxtw_k = np.array([maxtw[M[k] != 0].max() if np.any(M[k] != 0) else 0.0 for k in range(K)])
                mext = outside(M)
                shape = (nC, K, m)
                ci, ki, mi = (a.ravel() for a in np.indices(shape))
                nn = ci.size
                frt["mapping"].append(np.full(nn, MAPPINGS.index(mp), np.int8))
                frt["pset"].append(np.full(nn, sid, np.int8))
                frt["freq"].append(np.full(nn, f, np.int8))
                frt["mat"].append(np.full(nn, T, np.float32))
                frt["cpn"].append(cn[mi, 0].astype(np.float32))
                frt["notional"].append(cn[mi, 1].astype(np.float32))
                frt["curve"].append(ci.astype(np.int8))
                for q, col in (("b0", 0), ("b1", 1), ("b2", 2)):
                    frt[q].append(curve_par[ci, col].astype(np.float32))
                frt["node"].append(ki.astype(np.int8))
                frt["tenor"].append(TENORS[ki].astype(np.float32))
                frt["price"].append(np.broadcast_to(P0[:, None, :], shape).ravel())
                for q in ("A", "F", "C", "G"):
                    frt[q].append(mapped[q].ravel())
                frt["gross"].append(gross_k.ravel())
                frt["par01"].append(np.broadcast_to(par01[:, None, :], shape).ravel())
                frt["maxtw"].append(maxtw_k[ki].astype(np.float32))
                frt["map_extrap"].append(mext[ki])
                frt["curve_extrap"].append(np.full(nn, cext))
                frt["curve_lev"].append(np.full(nn, clev, np.float32))
                frt["map_lev"].append(np.max(np.abs(M), axis=1)[ki].astype(np.float32))
    return ({k: np.concatenate(v) for k, v in frt.items()}, {k: np.concatenate(v) for k, v in pil.items()},
            psets)


# ----------------------------------------------------------------------------- helpers
def pct_err(F, A):
    e = np.full(A.shape, np.nan)
    nz = A != 0
    e[nz] = 100.0 * (F[nz] / A[nz] - 1.0)
    return e


def md_table(header, rows, fmts):
    out = ["| " + " | ".join(header) + " |", "|" + "---|" * len(header)]
    for r in rows:
        out.append("| " + " | ".join(f.format(v) if isinstance(f, str) else f(v) for f, v in zip(fmts, r)) + " |")
    return "\n".join(out)


def pctf(v):
    if not np.isfinite(v):
        return "-"
    return f"{v:.4f}%" if abs(v) < 1 else f"{v:.3f}%" if abs(v) < 10 else f"{v:.1f}%"


def category(d):
    """0: no extrapolation, 1: curve only, 2: mapping only, 3: both."""
    return d["curve_extrap"].astype(int) + 2 * d["map_extrap"].astype(int)


CATS = ("no extrapolation", "curve extrap. only", "mapping extrap. only", "curve + mapping extrap.")


# ----------------------------------------------------------------------------- analysis
def analyse(d, p, psets):
    L = []
    w = L.append
    A, F, C, G = d["A"], d["F"], d["C"], d["G"]
    mp_ = d["mapping"]
    nz = A != 0
    e = pct_err(F, A)
    e1 = np.full(A.shape, np.nan)
    e1[nz] = 100 * 0.5 * H * G[nz] / A[nz]
    ep = pct_err(p["F"], p["A"])
    rho = np.full(A.shape, np.inf)
    rho[nz] = 100 * U * np.abs(d["price"][nz]) / (H * np.abs(A[nz]))
    kappa = np.full(A.shape, np.nan)
    kappa[nz] = d["gross"][nz] / np.abs(A[nz])
    keep = nz & (np.abs(A) * H >= THR_ABS)
    keep_p = (p["A"] != 0) & (np.abs(p["A"]) * H >= THR_ABS)
    cat = category(d)

    w("# FD(1bp) vs analytic sensitivities: random pricing pillars mapped to the FRTB grid\n")
    w(f"- Linear interpolation with **{CURVE_EXTRAP}** extrapolation on the pricing curve; linear "
      "interpolation-extrapolation in the mapping. Every target point uses at most two nodes.")
    w(f"- e = 100·(FD/A − 1) %, benchmark A = analytic. Primary filter: |A_k|·1bp ≥ {THR_ABS:g} ccy per 1mm notional.")
    w(f"- FRTB-level observations: {A.size:,}; pillar-level: {p['A'].size:,}. "
      f"{len(NS_B0) * len(NS_B1) * len(NS_B2)} Nelson-Siegel curves × {COUPONS.size} coupons × {FREQS.size} freqs × "
      f"{MATURITIES.size} maturities × N=±1e6.")
    w("- **alloc**: each pillar delta split onto its two bracketing FRTB tenors (end pair, extrapolated, "
      "outside [0.25y, 30y]); PV01-preserving. **interp**: sensitivity profile s(τ_j) linearly "
      "inter/extrapolated at each FRTB tenor from two pillars; not PV01-preserving. **grid**: pillars = FRTB grid.\n")

    w("## 0. Random pillar sets\n")
    rows = []
    for s, pp in enumerate(psets):
        xa = " ".join(f"{t:g}" for t, fl in zip(TENORS, outside(mapping_matrix(pp, "alloc"))) if fl) or "-"
        xi = " ".join(f"{t:g}" for t, fl in zip(TENORS, outside(mapping_matrix(pp, "interp"))) if fl) or "-"
        rows.append((s, pp.size, ", ".join(f"{x:g}" for x in pp), xa, xi))
    w(md_table(["set", "n", "pillars (y)", "FRTB tenors hit by extrapolation: alloc", "... : interp"], rows,
               ["{}"] * 5))
    w("\nCurve extrapolation is active for a bond when a cash flow lies before the first or after the last pillar.\n")

    # ---------------- 1. headline
    w("## 1. Headline: distribution of |e| (primary filter)\n")
    rows = []
    a = np.abs(ep[keep_p])
    rows.append((LABEL["pillar"], keep_p.sum(), np.median(a), np.quantile(a, .95), np.quantile(a, .99), a.max(),
                 np.mean(a > 0.1), np.mean(a > 1)))
    for k_, mp in enumerate(MAPPINGS):
        sel = keep & (mp_ == k_)
        a = np.abs(e[sel])
        rows.append((LABEL[mp], sel.sum(), np.median(a), np.quantile(a, .95), np.quantile(a, .99), a.max(),
                     np.mean(a > 0.1), np.mean(a > 1)))
    w(md_table(["setup", "n", "median", "q95", "q99", "max", "share > 0.1%", "share > 1%"], rows,
               ["{}", "{:,}", pctf, pctf, pctf, pctf, "{:.4f}", "{:.5f}"]))
    w("\nWorst cases:\n")
    rows = []
    for k_, mp in enumerate(MAPPINGS):
        sel = keep & (mp_ == k_)
        j = np.flatnonzero(sel)[np.argmax(np.abs(e[sel]))]
        ps = int(d["pset"][j])
        rows.append((LABEL[mp], e[j], f"set {ps}" if ps >= 0 else "grid", f"{d['tenor'][j]:g}y", f"{d['mat'][j]:g}y",
                     f"{d['cpn'][j]:.3f}", int(d["freq"][j]), f"{A[j] * H:.3g}", f"{A[j] / d['par01'][j]:.2e}",
                     f"{kappa[j]:.3g}", CATS[cat[j]]))
    w(md_table(["setup", "e", "pillars", "tenor", "maturity", "coupon", "f", "A·1bp", "A/par01", "kappa",
                "extrapolation"], rows, ["{}", pctf] + ["{}"] * 9))
    w("")

    # ---------------- 2. mechanism
    w("## 2. Mechanism: where extrapolation enters\n")
    w("'curve extrap.': the bond has a cash flow outside the pillar range (weights > 1 and < 0 in the pricing "
      "curve). 'mapping extrap.': the FRTB tenor's mapping row has a weight < 0 or > 1.\n")
    rows = []
    for c in (False, True):
        s2 = keep_p & (p["curve_extrap"] == c)
        if s2.any():
            a = np.abs(ep[s2])
            rows.append((LABEL["pillar"], "curve extrap." if c else "no extrapolation", s2.sum(), np.median(a),
                         np.quantile(a, .99), a.max(),
                         np.mean(np.sign(p["F"][s2] - p["A"][s2]) == np.sign(p["notional"][s2]))))
    for k_ in (0, 1, 2):
        for c in range(4):
            s2 = keep & (mp_ == k_) & (cat == c)
            if not s2.any():
                continue
            a = np.abs(e[s2])
            rows.append((LABEL[MAPPINGS[k_]], CATS[c], s2.sum(), np.median(a), np.quantile(a, .99), a.max(),
                         np.mean(np.sign(F[s2] - A[s2]) == np.sign(d["notional"][s2]))))
    w(md_table(["setup", "category", "n", "median |e|", "q99 |e|", "max |e|", "share sign(FD−A)=sign(N)"], rows,
               ["{}", "{}", "{:,}", pctf, pctf, pctf, "{:.4f}"]))
    w("\nWith all curve and mapping weights in [0, 1], each term of A_k and of FD_k − A_k has the sign of the "
      "position: e_k is a convex combination of cash-flow errors and |e_k| ≤ 100·h·T/2 (0.15% at 30y). Weights "
      "> 1 stretch that bound by the weight; negative weights produce +/− mixtures: the mapped delta can nearly "
      "cancel while the error term does not (relative error amplified by κ), and with negative mapping weights "
      "the error term can change sign.\n")

    w("### Cancellation index κ\n")
    w("κ_k = Σ_j|M_kj| Σ_i|CF DF t w_ij| / |A_k| ≥ 1, with equality iff no +/− mixture enters tenor k. It is the "
      "sign of the weights that creates mixtures (a weight −0.26 does, a weight 1.8 does not). Two separate effects: "
      "weights > 1 (curve extrapolation) raise the no-mixture bound linearly, 100·(h/2)·max t|w| (e.g. t·w = 30·6 "
      "→ 0.9%); sign mixtures multiply it by κ: |e_k| ≤ 100·(h/2)·max t|w|·κ_k (section 6).\n")
    bins = [1.0, 1.0 + 1e-9, 1.5, 3.0, 10.0, 100.0, np.inf]
    rows = []
    for k_ in (1, 2):
        for lo_, hi_ in zip(bins[:-1], bins[1:]):
            s2 = keep & (mp_ == k_) & (kappa >= lo_) & (kappa < hi_)
            if s2.any():
                a = np.abs(e[s2])
                rows.append((LABEL[MAPPINGS[k_]], "1 (no mixture)" if hi_ == 1 + 1e-9 else f"[{lo_:g}, {hi_:g})",
                             s2.sum(), np.median(a), np.quantile(a, .99), a.max(),
                             np.median(np.abs(A[s2]) / np.abs(d["par01"][s2]))))
    w(md_table(["setup", "κ", "n", "median |e|", "q99 |e|", "max |e|", "median |A_k|/|par01|"], rows,
               ["{}", "{}", "{:,}", pctf, pctf, pctf, "{:.2e}"]))
    w("")

    # ---------------- 3. sign structure
    w("## 3. Sign structure (primary filter)\n")
    rows = []
    for k_, mp in enumerate(MAPPINGS):
        for s, sn in ((1, "long"), (-1, "short")):
            sel = keep & (mp_ == k_) & (np.sign(d["notional"]) == s)
            rows.append((LABEL[mp], sn, sel.sum(), np.mean(A[sel] > 0), np.mean(np.sign(F[sel] - A[sel]) == s),
                         np.mean(e[sel] < 0)))
    w(md_table(["setup", "position", "n", "share A>0", "share sign(FD−A)=sign(N)", "share e<0 (|FD|<|A|)"], rows,
               ["{}", "{}", "{:,}", "{:.4f}", "{:.4f}", "{:.4f}"]))
    w("")

    # ---------------- 4. by node
    w("## 4. By FRTB tenor: max |e| (q99 |e|), primary filter\n")
    rows = []
    for k in range(K):
        r = [f"{TENORS[k]:g}y"]
        for k_ in range(3):
            a = np.abs(e[keep & (mp_ == k_) & (d["node"] == k)])
            r.append(f"{pctf(a.max())} ({pctf(np.quantile(a, .99))})" if a.size else "-")
        r.append(pctf(100 * 0.5 * H * TENORS[k]))
        rows.append(r)
    w(md_table(["tenor"] + list(MAPPINGS) + ["h·T/2"], rows, ["{}"] * 5))
    w("")

    # ---------------- 5. threshold
    w("## 5. Max |e| vs threshold\n")
    rows = []
    filt = [(f"abs ≥ {t:g} per 1mm", lambda t=t: np.abs(A) * H >= t) for t in (0.01, 0.1, 1, 10, 100)] + \
           [(f"rel ≥ {a:g}·|par01|", lambda a=a: np.abs(A) >= a * np.abs(d["par01"])) for a in THR_REL_GRID]
    for name, fn in filt:
        msk = fn() & nz
        rows.append([name] + [pctf(np.max(np.abs(e[msk & (mp_ == k_)]))) for k_ in range(3)])
    w(md_table(["filter"] + list(MAPPINGS), rows, ["{}"] * 4))
    w("")

    # ---------------- 6. exactness
    w("## 6. Exactness checks\n")
    rows = []
    for k_, mp in enumerate(MAPPINGS):
        sel = keep & (mp_ == k_)
        trunc = sel & (np.abs(e) > 1e3 * rho)
        bnd = 100 * 0.5 * H * d["maxtw"][trunc] * kappa[trunc]
        rows.append((LABEL[mp], np.max(np.abs(e[sel] - e1[sel])), np.max(np.abs(e[trunc]) / bnd),
                     np.nanmax(kappa[sel]), (sel & ~trunc).sum(), np.max(np.abs(pct_err(C[sel], A[sel])))))
    w(md_table(["setup", "max |e − 100(h/2)ΣMG/ΣMA| (pp)", "max |e| / bound", "max kappa", "n roundoff-level",
                "max |e| central diff."], rows, ["{}", "{:.2e}", "{:.4f}", "{:.3g}", "{:,}", pctf]))
    w("\nbound = 100·(h/2)·max t|w|·κ_k, κ_k = Σ_j|M_kj| Σ_i|CF DF t w_ij| / |A_k| (=1 without +/− mixtures).\n")

    # ---------------- 7. ceteris paribus
    w("## 7. Ceteris-paribus variability of e\n")
    w("Group by all dimensions except the one moved; median / q95 of range(e)/mean|e| within groups and share of "
      "groups where e changes sign. Sample: |A_k| ≥ 1% |par01|.\n")
    idx = {
        "pillar set": d["pset"].astype(np.int64) + 1,
        "freq": np.searchsorted(FREQS, d["freq"]).astype(np.int64),
        "maturity": np.searchsorted(MATURITIES, d["mat"].astype(float)).astype(np.int64),
        "coupon": np.searchsorted(COUPONS, d["cpn"].astype(float)).astype(np.int64),
        "notional": np.searchsorted(NOTIONALS, d["notional"].astype(float)).astype(np.int64),
        "NS level": np.argmin(np.abs(d["b0"][:, None] - NS_B0[None]), 1),
        "NS slope": np.argmin(np.abs(d["b1"][:, None] - NS_B1[None]), 1),
        "NS curv.": np.argmin(np.abs(d["b2"][:, None] - NS_B2[None]), 1),
        "node": d["node"].astype(np.int64),
    }
    dims = {k: int(v.max()) + 1 for k, v in idx.items()}
    base = nz & (np.abs(A) >= 1e-2 * np.abs(d["par01"]))
    rows = []
    for k_ in (1, 2):
        for Fk in ["NS level", "NS slope", "NS curv.", "coupon", "freq", "maturity", "pillar set", "node"]:
            sel = base & (mp_ == k_)
            others = [k for k in idx if k != Fk]
            gid = np.ravel_multi_index(tuple(idx[k][sel] for k in others), tuple(dims[k] for k in others))
            _, inv, cnt = np.unique(gid, return_inverse=True, return_counts=True)
            ee = e[sel]
            g = inv.max() + 1
            emax = np.full(g, -np.inf); emin = np.full(g, np.inf)
            np.maximum.at(emax, inv, ee); np.minimum.at(emin, inv, ee)
            mabs = np.bincount(inv, weights=np.abs(ee)) / cnt
            ok = cnt >= 2
            rr = (emax - emin)[ok] / mabs[ok]
            rows.append((LABEL[MAPPINGS[k_]], Fk, ok.sum(), np.median(rr), np.quantile(rr, .95),
                         np.mean((emax[ok] > 0) & (emin[ok] < 0))))
    w(md_table(["setup", "factor moved", "groups", "median range/mean|e|", "q95", "share sign change"], rows,
               ["{}", "{}", "{:,}", "{:.2e}", "{:.2e}", "{:.3f}"]))
    w("")
    return "\n".join(L), e, ep, kappa, keep, keep_p


# ----------------------------------------------------------------------------- plots
def plots(d, p, e, ep, keep, keep_p):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.ticker import FuncFormatter

    ink, ink2, grid = "#191919", "#666666", "#e6e6e6"
    COL = {"grid": "#191919", "pillar": "#9c9c9c", "alloc": "#257de0", "interp": "#f47230"}
    plt.rcParams.update({"axes.edgecolor": ink2, "axes.labelcolor": ink, "xtick.color": ink2, "ytick.color": ink2,
                         "axes.spines.top": False, "axes.spines.right": False, "axes.grid": True,
                         "grid.color": grid, "grid.linewidth": 0.6, "font.size": 9, "axes.titlesize": 10})
    pfmt = FuncFormatter(lambda v, _: f"{v:.4g}%")
    A = d["A"]
    mp_ = d["mapping"]
    sub = f"linear curve ({CURVE_EXTRAP} extrapolation), |A|·1bp ≥ {THR_ABS:g} per 1mm"

    # ---- Fig 1: percentile bands per FRTB tenor
    fig, axes = plt.subplots(1, 3, figsize=(13, 4.4), dpi=150)
    for k_, ax in enumerate(axes):
        col = COL[MAPPINGS[k_]] if k_ else "#257de0"
        S = []
        for k in range(K):
            v = e[keep & (mp_ == k_) & (d["node"] == k)]
            S.append(np.quantile(v, [0, .01, .05, .5, .95, .99, 1]) if v.size else [np.nan] * 7)
        S = np.array(S)
        x = np.arange(K)
        ax.vlines(x, S[:, 1], S[:, 5], color=col, lw=1.2, alpha=0.6, label="1–99%")
        ax.vlines(x, S[:, 2], S[:, 4], color=col, lw=6, alpha=0.9, label="5–95%")
        ax.scatter(x, S[:, 3], color="white", edgecolor=ink, s=14, zorder=3, label="median")
        ax.scatter(x, S[:, 0], marker="v", color=ink2, s=10, zorder=3, label="min / max")
        ax.scatter(x, S[:, 6], marker="^", color=ink2, s=10, zorder=3)
        ax.scatter(x, -50 * H * TENORS, marker="_", s=120, color=ink, lw=1.2, zorder=4,
                   label="−h·T/2 (no-mixture bound)")
        ax.axhline(0, color=ink2, lw=0.8)
        lo, hi = min(np.nanmin(S[:, 1]), -50 * H * TENORS.max()), max(np.nanmax(S[:, 5]), 0.0)
        pad = 0.15 * (hi - lo + 1e-12)
        ax.set_ylim(lo - pad, hi + pad)
        for k in range(K):
            for val, yv, va, dy, tag in ((S[k, 0], lo - pad, "bottom", 3, "min"), (S[k, 6], hi + pad, "top", -3, "max")):
                if np.isfinite(val) and (val < lo - pad or val > hi + pad):
                    ax.annotate(f"{tag} {pctf(val)}".replace("-", "−"), (k, yv), xytext=(0, dy),
                                textcoords="offset points", ha="center", va=va, fontsize=6.5, color=ink,
                                rotation=90, zorder=5,
                                bbox=dict(boxstyle="square,pad=0.15", fc="white", ec="none", alpha=0.9))
        ax.yaxis.set_major_formatter(pfmt)
        ax.set_xticks(x, [f"{t:g}" for t in TENORS])
        ax.set_xlabel("FRTB tenor (y)")
        if k_ == 0:
            ax.set_ylabel("100·(FD/analytic − 1)")
            ax.legend(frameon=False, fontsize=7, loc="lower left")
        ax.set_title({0: "FRTB-grid pillars (baseline)", 1: "random pillars → allocation",
                      2: "random pillars → value interpolation"}[k_], loc="left", color=ink)
    fig.suptitle(f"Percentage error per FRTB tenor — {sub}; extremes outside the window printed at the edge",
                 x=0.01, ha="left", color=ink)
    fig.tight_layout()
    fig.savefig(OUT / "fig1_error_by_tenor.png")
    plt.close(fig)

    # ---- Fig 2: exceedance
    fig, ax = plt.subplots(figsize=(7, 4.3), dpi=150)
    xs = np.logspace(-4, 2, 300)
    series = [(LABEL["grid"], COL["grid"], "-", np.abs(e[keep & (mp_ == 0)])),
              (LABEL["pillar"], COL["pillar"], "--", np.abs(ep[keep_p])),
              (LABEL["alloc"], COL["alloc"], "-", np.abs(e[keep & (mp_ == 1)])),
              (LABEL["interp"], COL["interp"], "-", np.abs(e[keep & (mp_ == 2)]))]
    for name, col, ls, a in series:
        a = np.sort(a)
        ex = 1 - np.searchsorted(a, xs, side="right") / a.size
        ax.plot(xs, np.where(ex > 0, ex * 100, np.nan), color=col, lw=2, ls=ls, label=name)
    ax.axvline(0.15, color=ink2, lw=0.8, ls=":")
    ax.text(0.155, 50, "0.15% = h·30y/2", fontsize=7, color=ink2)
    ax.set_xscale("log"); ax.set_yscale("log")
    ax.set_ylim(2e-5, 105)
    ax.xaxis.set_major_formatter(pfmt)
    ax.yaxis.set_major_formatter(FuncFormatter(lambda v, _: f"{v:g}%"))
    ax.set_xlabel("|percentage error| threshold x")
    ax.set_ylabel("share of sensitivities with |error| > x")
    ax.legend(frameon=False, fontsize=8, loc="lower left")
    ax.set_title(f"How often is the error larger than x?  ({sub})", loc="left", color=ink, fontsize=9)
    fig.tight_layout()
    fig.savefig(OUT / "fig2_exceedance.png")
    plt.close(fig)

    # ---- Fig 3: max |e| vs threshold (relative and absolute)
    fig, axes = plt.subplots(1, 2, figsize=(11, 4), dpi=150, sharey=True)
    xs_rel = np.logspace(-5, np.log10(0.3), 50)
    xs_abs = np.logspace(-3, 3, 50)
    for ax, xs_, kind in ((axes[0], xs_rel, "rel"), (axes[1], xs_abs, "abs")):
        for k_ in range(3):
            si = (mp_ == k_) & (A != 0)
            r = (np.abs(A) / np.abs(d["par01"]))[si] if kind == "rel" else (np.abs(A) * H)[si]
            a = np.abs(e[si])
            o = np.argsort(-r)
            cm = np.maximum.accumulate(a[o])
            pos = np.searchsorted(-r[o], -xs_, side="right") - 1
            ax.plot(xs_ * (100 if kind == "rel" else 1), np.where(pos >= 0, cm[np.maximum(pos, 0)], np.nan),
                    color=COL[MAPPINGS[k_]], lw=2, label=LABEL[MAPPINGS[k_]])
        ax.set_xscale("log"); ax.set_yscale("log")
        ax.yaxis.set_major_formatter(pfmt)
        if kind == "rel":
            ax.xaxis.set_major_formatter(FuncFormatter(lambda v, _: f"{v:g}%"))
            ax.set_xlabel("threshold: |sensitivity| as % of the bond's parallel PV01")
            ax.set_ylabel("max |percentage error| above threshold")
            ax.legend(frameon=False, fontsize=8)
        else:
            ax.set_xlabel("threshold: |sensitivity|·1bp, ccy per 1mm notional")
    fig.suptitle(f"Worst-case error vs materiality threshold — {sub.split(',')[0]}", x=0.01, ha="left", color=ink)
    fig.tight_layout()
    fig.savefig(OUT / "fig3_max_error_vs_threshold.png")
    plt.close(fig)

    # ---- Fig 4: extrapolation categories
    cat = category(d)
    fig, ax = plt.subplots(figsize=(9, 4.6), dpi=150)
    labels, q99, mx, ns = [], [], [], []
    for k_ in (1, 2):
        for c in range(4):
            sel = keep & (mp_ == k_) & (cat == c)
            if not sel.any():
                continue
            a = np.abs(e[sel])
            labels.append(f"{MAPPINGS[k_]}: {CATS[c]}")
            q99.append(np.quantile(a, .99)); mx.append(a.max()); ns.append(sel.sum())
    y = np.arange(len(labels))[::-1]
    ax.barh(y + 0.2, mx, height=0.38, color="#84b9f3", label="max")
    ax.barh(y - 0.2, q99, height=0.38, color="#1757ac", label="99th percentile")
    for yi, a1, a2, nn in zip(y, mx, q99, ns):
        ax.text(a1 * 1.1, yi + 0.2, pctf(a1), va="center", fontsize=7, color=ink)
        ax.text(a2 * 1.1, yi - 0.2, f"{pctf(a2)}   (n={nn:,})", va="center", fontsize=7, color=ink)
    ax.axvline(0.15, color=ink2, lw=0.8, ls=":")
    ax.set_xscale("log")
    ax.set_yticks(y, labels)
    ax.xaxis.set_major_formatter(pfmt)
    ax.set_xlabel("|percentage error|")
    ax.set_xlim(right=max(mx) * 15)
    ax.legend(frameon=False, fontsize=8, loc="lower right")
    ax.set_title("Errors exceed the no-mixture bound (0.15%, dotted) only where extrapolation creates weights "
                 "outside [0, 1]", loc="left", color=ink, fontsize=9)
    fig.tight_layout()
    fig.savefig(OUT / "fig4_extrapolation_effect.png")
    plt.close(fig)


# ----------------------------------------------------------------------------- main
def main():
    global CURVE_EXTRAP, OUT
    ap = argparse.ArgumentParser()
    ap.add_argument("--curve-extrap", choices=("linear", "flat"), default="linear")
    ap.add_argument("--no-parquet", action="store_true")
    args = ap.parse_args()
    CURVE_EXTRAP = args.curve_extrap
    if CURVE_EXTRAP != "linear":
        OUT = OUT.with_name(OUT.name + f"_{CURVE_EXTRAP}")
    OUT.mkdir(exist_ok=True)
    t0 = time.perf_counter()
    d, p, psets = run()
    t1 = time.perf_counter()
    report, e, ep, kappa, keep, keep_p = analyse(d, p, psets)
    plots(d, p, e, ep, keep, keep_p)
    if not args.no_parquet:
        d["pct_err"] = e
        d["kappa"] = kappa
        pq.write_table(pa.table(d), OUT / "frtb_level.parquet", compression="zstd")
    t2 = time.perf_counter()
    report += f"\n_Runtime: engine {t1 - t0:.1f}s, analysis+plots+IO {t2 - t1:.1f}s._\n"
    (OUT / "report.md").write_text(report)
    print(report)


if __name__ == "__main__":
    main()
