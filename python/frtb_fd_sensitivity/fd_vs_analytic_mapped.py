"""
Analytic vs 1bp forward-difference sensitivities computed on a pricing curve with RANDOM pillars
(not on the FRTB grid), then mapped to the FRTB SA GIRR tenors by linear interpolation-extrapolation.

Pricing
-------
Zero curve on pillars tau_1 < ... < tau_n (random, none on the FRTB grid), continuous compounding,
'linear' or natural cubic 'spline' interpolation on zero rates, flat extrapolation:
  r(t) = sum_j w_j(t) r_j.   Bond (single product): P = sum_i CF_i exp(-r(t_i) t_i).
Pillar sensitivities: A_j = -sum_i CF_i DF_i t_i w_ij (analytic), F_j = [P(r + h e_j) - P(r)]/h, h = 1bp.

Mapping to FRTB tenors T_k (same linear map M applied to both A and F):
  'alloc'  : s_k = sum_j M_kj s_j,  M_kj = linear hat of node k evaluated at tau_j, linearly extrapolated
             beyond [T_1, T_K] (each pillar delta split onto its two neighbouring FRTB nodes; PV01-preserving,
             column sums = 1).
  'interp' : s_k = sum_j M_kj s_j,  M_kj = weights that linearly interpolate/extrapolate the sensitivity
             profile {(tau_j, s_j)} at T_k (row sums = 1; NOT PV01-preserving).
  'grid'   : baseline, pillars = FRTB grid, M = I (the original study).

Error metric: e_k = 100 * (F_k / A_k - 1) [%], benchmark = analytic.
Exact: F_k - A_k = sum_j M_kj sum_i CF DF (e^{-x_ij} - 1 + x_ij)/h, x_ij = h t_i w_ij
       ~ (h/2) sum_j M_kj G_j,  G_j = sum_i CF DF t_i^2 w_ij^2  (sign(N) for every j).
Negative M_kj (extrapolation) breaks the sign coherence of numerator and denominator.

Notional: the relative error is exactly homogeneous of degree 0 in N (verified in fd_vs_analytic.py to
roundoff), so only N = +-1e6 is computed; the absolute threshold is quoted per 1mm notional and
scales as THR * |N| / 1e6 for any other notional.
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
CURVE_INTERPS = ("linear", "spline")
MAPPINGS = ("grid", "alloc", "interp")
N_PILLAR_SETS = 16
MAX_GAP_RATIO = 4.0      # bound on adjacent pillar-gap ratio (natural spline is ill-conditioned beyond)
SEED = 20261201

THR_ABS = 1.0          # primary filter: |A_k| * 1bp >= THR_ABS ccy per 1mm notional
THR_REL_GRID = [0.0, 1e-4, 1e-3, 1e-2, 2e-2, 5e-2, 1e-1, 2e-1]

OUT = pathlib.Path(__file__).resolve().parent / "out_mapped"


# ----------------------------------------------------------------------------- building blocks
def ns_curve(b0, b1, b2, tau, t):
    x = t / tau
    l1 = (1.0 - np.exp(-x)) / x
    return b0 + b1 * l1 + b2 * (l1 - np.exp(-x))


def lin_weights(x, knots):
    """L[i, j]: linear interpolation weights of x_i on knots, LINEAR extrapolation outside."""
    x = np.atleast_1d(x)
    a = np.clip(np.searchsorted(knots, x, side="right") - 1, 0, knots.size - 2)
    u = (x - knots[a]) / (knots[a + 1] - knots[a])
    L = np.zeros((x.size, knots.size))
    r = np.arange(x.size)
    L[r, a] = 1.0 - u
    L[r, a + 1] += u
    return L


def curve_weights(t, pillars, interp):
    """W[i, j] = d r(t_i) / d r_j, FLAT extrapolation (pricing curve)."""
    tc = np.clip(t, pillars[0], pillars[-1])
    if interp == "linear":
        return lin_weights(tc, pillars)
    W = CubicSpline(pillars, np.eye(pillars.size), bc_type="natural", axis=0)(tc)
    W[np.abs(W) < 1e-12] = 0.0
    return W


def mapping_matrix(pillars, mapping):
    """M[k, j]: FRTB node k <- pillar j."""
    if mapping == "grid":
        return np.eye(K)
    if mapping == "alloc":
        return lin_weights(pillars, TENORS).T
    if mapping == "interp":
        return lin_weights(TENORS, pillars)
    raise ValueError(mapping)


def schedule(T, f):
    n = int(np.floor(T * f + 1e-9))
    t = T - np.arange(n, -1, -1) / f
    return t[t > 1e-9]


def random_pillar_sets(rng, n_sets, max_gap_ratio=None):
    """Random pillar sets built gap by gap: first pillar lo ~ logU[0.05, 0.6], target end hi ~ logU[12, 50]
    (so some sets are narrower than the FRTB grid -> extrapolation in 'interp', some wider -> in 'alloc'),
    successive gaps g_{j+1} = g_j * r, r ~ logU[1/MAX_GAP_RATIO, MAX_GAP_RATIO] (realistic curves: <= ~4).
    No pillar within 1% of an FRTB tenor; 5..20 pillars."""
    gr = MAX_GAP_RATIO if max_gap_ratio is None else max_gap_ratio
    sets = []
    while len(sets) < n_sets:
        lo = np.exp(rng.uniform(np.log(0.05), np.log(0.6)))
        hi = np.exp(rng.uniform(np.log(12.0), np.log(50.0)))
        g = lo * np.exp(rng.uniform(np.log(0.5), np.log(3.0)))
        p = [lo]
        while p[-1] < hi and len(p) < 20:
            p.append(p[-1] + g)
            g *= np.exp(rng.uniform(-np.log(gr), np.log(gr)))
        p = np.array(p)
        if p.size < 5 or p[-1] < 12.0:
            continue
        if np.min(np.abs(p[:, None] - TENORS[None]) / TENORS[None]) < 0.01:
            continue
        sets.append(np.round(p, 4))
    return sets


def build_curves():
    grid = np.array(list(itertools.product(NS_B0, NS_B1, NS_B2)))
    return grid


# ----------------------------------------------------------------------------- engine
def run():
    rng = np.random.default_rng(SEED)
    psets = random_pillar_sets(rng, N_PILLAR_SETS)
    curve_par = build_curves()
    nC = curve_par.shape[0]
    cn = np.array(list(itertools.product(COUPONS, NOTIONALS)))
    m = cn.shape[0]

    # (mapping, set) jobs; 'grid' baseline is set id -1 with pillars = TENORS
    jobs = [("grid", -1, TENORS)] + [(mp, s, p) for s, p in enumerate(psets) for mp in ("alloc", "interp")]

    frt = {k: [] for k in ("mapping", "pset", "interp", "freq", "mat", "cpn", "notional", "curve", "b0", "b1",
                           "b2", "node", "tenor", "price", "A", "F", "C", "G", "gross", "par01", "maxtw",
                           "extrap", "negw")}
    pil = {k: [] for k in ("pset", "interp", "A", "F", "par01", "price")}   # pillar-level (pre-mapping)

    pillar_cache = {}
    for interp_id, interp in enumerate(CURVE_INTERPS):
        for mapping, sid, pillars in jobs:
            n = pillars.size
            R = np.stack([ns_curve(*g, NS_TAU, pillars) for g in curve_par])          # (nC, n)
            Rup = R[:, None, :] + H * np.eye(n)[None]
            Rdn = R[:, None, :] - H * np.eye(n)[None]
            M = mapping_matrix(pillars, mapping)                                      # (K, n)
            extrap = np.any(M < -1e-12, axis=1) | np.any(M > 1 + 1e-12, axis=1)     # (K,)
            negw = np.any(M < -1e-12, axis=1)
            for f, T in itertools.product(FREQS, MATURITIES):
                key = (interp_id, sid, f, T)
                if key not in pillar_cache:
                    t = schedule(T, f)
                    W = curve_weights(t, pillars, interp)                             # (ncf, n)
                    CF = np.zeros((t.size, m))
                    CF[:] = cn[:, 1] * cn[:, 0] / f
                    CF[-1] += cn[:, 1]
                    DF0 = np.exp(-(R @ W.T) * t)
                    P0 = DF0 @ CF                                                     # (nC, m)
                    Pu = np.exp(-(Rup @ W.T) * t) @ CF                                # (nC, n, m)
                    Pd = np.exp(-(Rdn @ W.T) * t) @ CF
                    tW = (t[:, None] * W).T                                           # (n, ncf)
                    A = -(DF0[:, None, :] * tW[None]) @ CF
                    G = (DF0[:, None, :] * (tW ** 2)[None]) @ CF
                    gross = (DF0[:, None, :] * np.abs(tW)[None]) @ np.abs(CF)
                    pillar_cache[key] = dict(P0=P0, A=A, F=(Pu - P0[:, None, :]) / H, C=(Pu - Pd) / (2 * H),
                                             G=G, gross=gross, maxtw=np.max(np.abs(tW), axis=1))
                    if mapping != "interp":           # store pillar-level once per (interp, set)
                        shp = A.shape
                        pil["pset"].append(np.full(A.size, sid, np.int8))
                        pil["interp"].append(np.full(A.size, interp_id, np.int8))
                        pil["A"].append(A.ravel())
                        pil["F"].append(pillar_cache[key]["F"].ravel())
                        pil["par01"].append(np.broadcast_to(A.sum(axis=1)[:, None, :], shp).ravel())
                        pil["price"].append(np.broadcast_to(P0[:, None, :], shp).ravel())
                pc = pillar_cache[key]
                mapped = {q: np.einsum("kj,cjm->ckm", M, pc[q]) for q in ("A", "F", "C", "G")}
                gross_k = np.einsum("kj,cjm->ckm", np.abs(M), pc["gross"])
                maxtw_k = np.array([np.max(pc["maxtw"][M[k] != 0]) if np.any(M[k] != 0) else 0.0
                                    for k in range(K)])
                shape = (nC, K, m)
                ci, ki, mi = (a.ravel() for a in np.indices(shape))
                nn = ci.size
                frt["mapping"].append(np.full(nn, MAPPINGS.index(mapping), np.int8))
                frt["pset"].append(np.full(nn, sid, np.int8))
                frt["interp"].append(np.full(nn, interp_id, np.int8))
                frt["freq"].append(np.full(nn, f, np.int8))
                frt["mat"].append(np.full(nn, T, np.float32))
                frt["cpn"].append(cn[mi, 0].astype(np.float32))
                frt["notional"].append(cn[mi, 1].astype(np.float32))
                frt["curve"].append(ci.astype(np.int8))
                frt["b0"].append(curve_par[ci, 0].astype(np.float32))
                frt["b1"].append(curve_par[ci, 1].astype(np.float32))
                frt["b2"].append(curve_par[ci, 2].astype(np.float32))
                frt["node"].append(ki.astype(np.int8))
                frt["tenor"].append(TENORS[ki].astype(np.float32))
                frt["price"].append(np.broadcast_to(pc["P0"][:, None, :], shape).ravel())
                for q in ("A", "F", "C", "G"):
                    frt[q].append(mapped[q].ravel())
                frt["gross"].append(gross_k.ravel())
                frt["par01"].append(np.broadcast_to(pc["A"].sum(axis=1)[:, None, :], shape).ravel())
                frt["maxtw"].append(maxtw_k[ki].astype(np.float32))
                frt["extrap"].append(extrap[ki])
                frt["negw"].append(negw[ki])
            # free cache for this (interp, set) once both mappings are done
            if mapping in ("grid", "interp"):
                pillar_cache.clear()
    frt = {k: np.concatenate(v) for k, v in frt.items()}
    pil = {k: np.concatenate(v) for k, v in pil.items()}
    return frt, pil, psets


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
    return f"{v:.4f}%" if abs(v) < 1 else f"{v:.3f}%" if abs(v) < 10 else f"{v:.1f}%"


def label(mp, ip):
    return {"grid": "FRTB-grid pillars (no mapping)", "alloc": "random pillars + allocation",
            "interp": "random pillars + value interpolation", "pillar": "random pillars, pre-mapping"}[mp] + \
        f" / {ip}"


# ----------------------------------------------------------------------------- analysis
def analyse(d, p, psets):
    L = []
    w = L.append
    A, F, C, G = d["A"], d["F"], d["C"], d["G"]
    e = pct_err(F, A)
    e1 = np.full(A.shape, np.nan)
    nz = A != 0
    e1[nz] = 100 * 0.5 * H * G[nz] / A[nz]
    ep = pct_err(p["F"], p["A"])
    rho = np.full(A.shape, np.inf)
    rho[nz] = 100 * U * np.abs(d["price"][nz]) / (H * np.abs(A[nz]))          # roundoff scale of e (in %)
    kappa = np.full(A.shape, np.nan)
    kappa[nz] = d["gross"][nz] / np.abs(A[nz])
    keep = nz & (np.abs(A) * H >= THR_ABS)
    keep_p = (p["A"] != 0) & (np.abs(p["A"]) * H >= THR_ABS)

    w("# FD(1bp) vs analytic sensitivities: random pricing pillars mapped to the FRTB grid\n")
    w(f"- Percentage error e = 100·(FD/A − 1) %, benchmark A = analytic. Primary filter: |A_k|·1bp ≥ {THR_ABS:g} ccy "
      f"per 1mm notional (scale linearly for other notionals; e itself is notional-invariant).")
    w(f"- FRTB-level observations: {A.size:,}; pillar-level: {p['A'].size:,}. Curves: "
      f"{len(NS_B0) * len(NS_B1) * len(NS_B2)} Nelson-Siegel; bonds: {COUPONS.size} coupons × {FREQS.size} freqs × "
      f"{MATURITIES.size} maturities × N=±1e6.")
    w("- Mappings: **alloc** splits each pillar delta onto the two neighbouring FRTB nodes (linear hat weights, "
      "linear extrapolation for pillars outside [0.25y, 30y]; PV01-preserving). **interp** linearly "
      "interpolates/extrapolates the pillar sensitivity profile s(τ_j) at each FRTB tenor (not PV01-preserving: "
      "level depends on pillar density). **grid** = original study (pillars on the FRTB grid).\n")

    w("## 0. Random pillar sets\n")
    rows = []
    for s, pp in enumerate(psets):
        Ma, Mi = mapping_matrix(pp, "alloc"), mapping_matrix(pp, "interp")
        xa = [f"{t:g}" for t, f in zip(TENORS, np.any(Ma < -1e-12, 1) | np.any(Ma > 1 + 1e-12, 1)) if f]
        xi = [f"{t:g}" for t, f in zip(TENORS, np.any(Mi < -1e-12, 1) | np.any(Mi > 1 + 1e-12, 1)) if f]
        rows.append((s, pp.size, ", ".join(f"{x:g}" for x in pp), " ".join(xa) or "-", " ".join(xi) or "-"))
    w(md_table(["set", "n", "pillars (y)", "FRTB nodes hit by extrapolation: alloc", "... : interp"], rows,
               ["{}", "{}", "{}", "{}", "{}"]))
    w("")

    # ---------------- 1. headline
    w("## 1. Headline: distribution of |e| (primary filter)\n")
    rows = []
    for ip in range(2):
        sel = keep_p & (p["interp"] == ip) & (p["pset"] >= 0)
        a = np.abs(ep[sel])
        rows.append((label("pillar", CURVE_INTERPS[ip]), sel.sum(), np.median(a), np.quantile(a, .95),
                     np.quantile(a, .99), a.max(), np.mean(a > 0.1), np.mean(a > 1)))
        for mp in range(3):
            sel = keep & (d["interp"] == ip) & (d["mapping"] == mp)
            a = np.abs(e[sel])
            rows.append((label(MAPPINGS[mp], CURVE_INTERPS[ip]), sel.sum(), np.median(a), np.quantile(a, .95),
                         np.quantile(a, .99), a.max(), np.mean(a > 0.1), np.mean(a > 1)))
    w(md_table(["setup", "n", "median", "q95", "q99", "max", "share > 0.1%", "share > 1%"], rows,
               ["{}", "{:,}", pctf, pctf, pctf, pctf, "{:.4f}", "{:.4f}"]))
    w("")
    w("Worst cases:\n")
    rows = []
    for ip in range(2):
        for mp in range(3):
            sel = keep & (d["interp"] == ip) & (d["mapping"] == mp)
            j = np.flatnonzero(sel)[np.argmax(np.abs(e[sel]))]
            ps = int(d["pset"][j])
            rows.append((label(MAPPINGS[mp], CURVE_INTERPS[ip]), e[j],
                         f"set {ps}" if ps >= 0 else "grid", f"{d['tenor'][j]:g}y", f"{d['mat'][j]:g}y",
                         f"{d['cpn'][j]:.3f}", int(d["freq"][j]), f"{A[j] * H:.3g}", f"{A[j] / d['par01'][j]:.2e}",
                         f"{kappa[j]:.3g}", bool(d["extrap"][j])))
    w(md_table(["setup", "e", "pillars", "node", "maturity", "coupon", "f", "A·1bp", "A/par01", "kappa",
                "node extrapolated"], rows,
               ["{}", pctf, "{}", "{}", "{}", "{}", "{}", "{}", "{}", "{}", "{}"]))
    w("")

    # ---------------- 2. where the inflation comes from
    w("## 2. Mechanism: extrapolated vs interpolated FRTB nodes\n")
    w("'extrapolated' = the node's mapping row has a weight < 0 or > 1 (a pillar outside the FRTB range in "
      "alloc; an FRTB tenor outside the pillar range in interp).\n")
    rows = []
    for ip in range(2):
        for mp in (1, 2):
            for ex in (False, True):
                sel = keep & (d["interp"] == ip) & (d["mapping"] == mp) & (d["extrap"] == ex)
                if not sel.any():
                    continue
                a = np.abs(e[sel])
                rows.append((label(MAPPINGS[mp], CURVE_INTERPS[ip]), "extrapolated" if ex else "interpolated",
                             sel.sum(), np.median(a), np.quantile(a, .99), a.max(),
                             np.mean(np.sign(F[sel] - A[sel]) == np.sign(d["notional"][sel])),
                             np.mean(kappa[sel] > 1 + 1e-9)))
    w(md_table(["setup", "node", "n", "median |e|", "q99 |e|", "max |e|", "share sign(FD−A)=sign(N)",
                "share kappa>1"], rows, ["{}", "{}", "{:,}", pctf, pctf, pctf, "{:.4f}", "{:.3f}"]))
    w("\nWith a linear pricing curve and only non-negative mapping weights, every term in both A_k and FD_k − A_k "
      "has the sign of the position: e_k is a convex combination of pillar errors and cannot exceed the "
      "pillar-level maximum (≈ h·τ_max/2). Negative weights (extrapolation) or non-local pricing weights (spline) "
      "create the +/− mixtures: the mapped delta can nearly cancel while the mapped convexity term does not, "
      "and the convexity term itself can change sign, breaking the sign rule sign(FD−A)=sign(N).\n")

    # ---------------- 3. sign structure
    w("## 3. Sign structure (primary filter)\n")
    rows = []
    for ip in range(2):
        for mp in range(3):
            for s, sn in ((1, "long"), (-1, "short")):
                sel = keep & (d["interp"] == ip) & (d["mapping"] == mp) & (np.sign(d["notional"]) == s)
                rows.append((label(MAPPINGS[mp], CURVE_INTERPS[ip]), sn, sel.sum(), np.mean(A[sel] > 0),
                             np.mean(np.sign(F[sel] - A[sel]) == s), np.mean(e[sel] < 0)))
    w(md_table(["setup", "position", "n", "share A>0", "share sign(FD−A)=sign(N)", "share e<0 (|FD|<|A|)"], rows,
               ["{}", "{}", "{:,}", "{:.4f}", "{:.4f}", "{:.4f}"]))
    w("\nLong/short rows are mirror images (homogeneity). Exceptions to sign(FD−A)=sign(N) in the 'grid' rows "
      "are roundoff-level (see original study); in mapped rows they are structural (negative weights).\n")

    # ---------------- 4. by node
    w("## 4. By FRTB node: max |e| (q99 |e|), primary filter\n")
    hdr = ["node"]
    cols_ = []
    for ip in range(2):
        for mp in range(3):
            hdr.append(f"{MAPPINGS[mp]}/{CURVE_INTERPS[ip]}")
            cols_.append((ip, mp))
    rows = []
    for k in range(K):
        r = [f"{TENORS[k]:g}y"]
        for ip, mp in cols_:
            sel = keep & (d["interp"] == ip) & (d["mapping"] == mp) & (d["node"] == k)
            a = np.abs(e[sel])
            r.append(f"{pctf(a.max())} ({pctf(np.quantile(a, .99))})" if a.size else "-")
        rows.append(r)
    w(md_table(hdr, rows, ["{}"] * len(hdr)))
    w("")

    # ---------------- 5. threshold
    w("## 5. Max |e| vs threshold\n")
    w("Absolute (per 1mm notional) and relative to the bond's parallel PV01 (|A_k| ≥ α·|Σ_j A_j|; "
      "notional-invariant).\n")
    rows = []
    filt = [(f"abs ≥ {t:g}", lambda t=t: np.abs(A) * H >= t) for t in (0.01, 0.1, 1, 10, 100)] + \
           [(f"rel ≥ {a:g}", lambda a=a: np.abs(A) >= a * np.abs(d["par01"])) for a in THR_REL_GRID[1:]]
    hdr = ["filter"] + [f"{MAPPINGS[mp]}/{CURVE_INTERPS[ip]}" for ip, mp in cols_]
    for name, fn in filt:
        msk = fn() & nz
        r = [name]
        for ip, mp in cols_:
            sel = msk & (d["interp"] == ip) & (d["mapping"] == mp)
            r.append(pctf(np.max(np.abs(e[sel]))))
        rows.append(r)
    w(md_table(hdr, rows, ["{}"] * len(hdr)))
    w("")

    # ---------------- 6. error decomposition & bound
    w("## 6. Exactness checks\n")
    rows = []
    for ip in range(2):
        for mp in range(3):
            sel = keep & (d["interp"] == ip) & (d["mapping"] == mp)
            trunc = sel & (np.abs(e) > 1e3 * rho[...])
            bnd = 100 * 0.5 * H * d["maxtw"][trunc] * kappa[trunc]
            ec = pct_err(C[sel], A[sel])
            rows.append((label(MAPPINGS[mp], CURVE_INTERPS[ip]), np.max(np.abs(e[sel] - e1[sel])),
                         np.max(np.abs(e[trunc]) / bnd), np.nanmax(kappa[sel]), (sel & ~trunc).sum(),
                         np.max(np.abs(ec))))
    w(md_table(["setup", "max |e − 100(h/2)ΣMG/ΣMA| (pp)", "max |e| / bound", "max kappa", "n roundoff-level",
                "max |e| central diff."], rows, ["{}", "{:.2e}", "{:.4f}", "{:.3g}", "{:,}", pctf]))
    w("\nbound = 100·(h/2)·max t|w|·κ_k with κ_k = Σ_j|M_kj| Σ_i|CF DF t w_ij| / |A_k| (first order). The leading "
      "term reproduces e to O(h²): the error is deterministic truncation, amplified by cancellation κ.\n")

    # ---------------- 7. ceteris paribus
    w("## 7. Ceteris-paribus variability of e\n")
    w("Group by all dimensions except the one moved; report median / q95 of range(e)/mean|e| within groups, and "
      "the share of groups where e changes sign. Sample: |A_k| ≥ 1% |par01|.\n")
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
    for ip in range(2):
        for mp in (1, 2):
            for Fk in ["NS level", "NS slope", "NS curv.", "coupon", "freq", "maturity", "pillar set", "node"]:
                sel = base & (d["interp"] == ip) & (d["mapping"] == mp)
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
                rows.append((label(MAPPINGS[mp], CURVE_INTERPS[ip]), Fk, ok.sum(), np.median(rr),
                             np.quantile(rr, .95), np.mean((emax[ok] > 0) & (emin[ok] < 0))))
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
    pfmt = FuncFormatter(lambda v, _: (f"{v:.4g}%"))
    A = d["A"]

    # ---- Fig 1: percentile bands per node, rows = curve interp, cols = mapping
    fig, axes = plt.subplots(2, 3, figsize=(13, 7.2), dpi=150, sharex=True)
    for ip in range(2):
        for mp in range(3):
            ax = axes[ip, mp]
            sel0 = keep & (d["interp"] == ip) & (d["mapping"] == mp)
            col = COL[MAPPINGS[mp]] if mp else "#257de0"
            stats = []
            for k in range(K):
                v = e[sel0 & (d["node"] == k)]
                stats.append(np.quantile(v, [0, .01, .05, .5, .95, .99, 1]) if v.size else [np.nan] * 7)
            S = np.array(stats)
            x = np.arange(K)
            ax.vlines(x, S[:, 1], S[:, 5], color=col, lw=1.2, alpha=0.6, label="1–99%")
            ax.vlines(x, S[:, 2], S[:, 4], color=col, lw=6, alpha=0.9, label="5–95%")
            ax.scatter(x, S[:, 3], color="white", edgecolor=ink, s=14, zorder=3, label="median")
            ax.scatter(x, S[:, 0], marker="v", color=ink2, s=10, zorder=3, label="min / max")
            ax.scatter(x, S[:, 6], marker="^", color=ink2, s=10, zorder=3)
            if mp == 0 and ip == 0:
                ax.scatter(x, -50 * H * TENORS, marker="_", s=120, color=ink, lw=1.2, zorder=4, label="bound −h·T/2")
            ax.axhline(0, color=ink2, lw=0.8)
            lo, hi = np.nanmin(S[:, 1]), np.nanmax(S[:, 5])
            pad = 0.15 * (hi - lo + 1e-12)
            ax.set_ylim(lo - pad, hi + pad)
            # annotate extremes outside the window
            for k in range(K):
                for val, yv, va, dy, tag in ((S[k, 0], lo - pad, "bottom", 3, "min"),
                                             (S[k, 6], hi + pad, "top", -3, "max")):
                    if np.isfinite(val) and (val < lo - pad or val > hi + pad):
                        ax.annotate(f"{tag} {pctf(val)}".replace("-", "\u2212"), (k, yv), xytext=(0, dy),
                                    textcoords="offset points", ha="center", va=va, fontsize=6.5,
                                    color=ink, rotation=90, zorder=5,
                                    bbox=dict(boxstyle="square,pad=0.15", fc="white", ec="none", alpha=0.9))
            ax.yaxis.set_major_formatter(pfmt)
            ax.set_xticks(x, [f"{t:g}" for t in TENORS])
            if ip == 1:
                ax.set_xlabel("FRTB tenor (y)")
            if mp == 0:
                ax.set_ylabel(f"{CURVE_INTERPS[ip]} curve\n100·(FD/analytic − 1)")
            ax.set_title({0: "FRTB-grid pillars (baseline)", 1: "random pillars → allocation",
                          2: "random pillars → value interpolation"}[mp], loc="left", color=ink)
            if ip == 0 and mp == 0:
                ax.legend(frameon=False, fontsize=7, loc="lower left")
    fig.suptitle(f"Percentage error of the 1bp forward difference vs analytic, per FRTB tenor "
                 f"(|A|·1bp ≥ {THR_ABS:g} per 1mm; extremes outside the window printed at the edge)",
                 x=0.01, ha="left", color=ink)
    fig.tight_layout()
    fig.savefig(OUT / "fig1_error_by_tenor.png")
    plt.close(fig)

    # ---- Fig 2: exceedance curves P(|e| > x)
    fig, axes = plt.subplots(1, 2, figsize=(11, 4), dpi=150, sharey=True)
    xs = np.logspace(-4, 2, 200)
    for ip, ax in enumerate(axes):
        series = [("FRTB-grid pillars", COL["grid"], np.abs(e[keep & (d["interp"] == ip) & (d["mapping"] == 0)])),
                  ("random pillars, before mapping", COL["pillar"],
                   np.abs(ep[keep_p & (p["interp"] == ip) & (p["pset"] >= 0)])),
                  ("→ allocation", COL["alloc"], np.abs(e[keep & (d["interp"] == ip) & (d["mapping"] == 1)])),
                  ("→ value interpolation", COL["interp"],
                   np.abs(e[keep & (d["interp"] == ip) & (d["mapping"] == 2)]))]
        for name, col, a in series:
            a = np.sort(a)
            ex = 1 - np.searchsorted(a, xs, side="right") / a.size
            ax.plot(xs, np.where(ex > 0, ex * 100, np.nan), color=col, lw=2,
                    ls="--" if "before" in name else "-", label=name)
        ax.set_xscale("log"); ax.set_yscale("log")
        ax.set_ylim(2e-5, 105)
        ax.xaxis.set_major_formatter(pfmt)
        ax.yaxis.set_major_formatter(FuncFormatter(lambda v, _: f"{v:g}%"))
        ax.set_xlabel("|percentage error| threshold x")
        ax.set_title(f"{CURVE_INTERPS[ip]} pricing curve", loc="left", color=ink)
        if ip == 0:
            ax.set_ylabel("share of sensitivities with |error| > x")
            ax.legend(frameon=False, fontsize=8, loc="lower left")
    fig.suptitle("How often is the forward-difference error larger than x?", x=0.01, ha="left", color=ink)
    fig.tight_layout()
    fig.savefig(OUT / "fig2_exceedance.png")
    plt.close(fig)

    # ---- Fig 3: max |e| vs relative threshold
    fig, axes = plt.subplots(1, 2, figsize=(11, 4), dpi=150, sharey=True)
    alph = np.logspace(-5, np.log10(0.3), 40)
    rel = np.abs(A) / np.abs(d["par01"])
    for ip, ax in enumerate(axes):
        for mp in range(3):
            si = (d["interp"] == ip) & (d["mapping"] == mp) & (A != 0)
            r, a = rel[si], np.abs(e[si])
            o = np.argsort(-r)
            cummax = np.maximum.accumulate(a[o])
            pos = np.searchsorted(-r[o], -alph, side="right") - 1
            ax.plot(alph * 100, np.where(pos >= 0, cummax[np.maximum(pos, 0)], np.nan),
                    color=COL[MAPPINGS[mp]], lw=2, label=label(MAPPINGS[mp], "").rstrip(" /"))
        ax.set_xscale("log"); ax.set_yscale("log")
        ax.xaxis.set_major_formatter(FuncFormatter(lambda v, _: f"{v:g}%"))
        ax.yaxis.set_major_formatter(pfmt)
        ax.set_xlabel("threshold: |sensitivity| as % of the bond's parallel PV01")
        ax.set_title(f"{CURVE_INTERPS[ip]} pricing curve", loc="left", color=ink)
        if ip == 0:
            ax.set_ylabel("max |percentage error| above threshold")
            ax.legend(frameon=False, fontsize=8)
    fig.suptitle("Worst-case error as a function of the materiality threshold", x=0.01, ha="left", color=ink)
    fig.tight_layout()
    fig.savefig(OUT / "fig3_max_error_vs_threshold.png")
    plt.close(fig)

    # ---- Fig 4: extrapolated vs interpolated nodes
    fig, axes = plt.subplots(1, 2, figsize=(11, 3.8), dpi=150, sharey=True)
    for ip, ax in enumerate(axes):
        labels, q99, mx = [], [], []
        for mp in (1, 2):
            for ex in (True, False):
                sel = keep & (d["interp"] == ip) & (d["mapping"] == mp) & (d["extrap"] == ex)
                a = np.abs(e[sel])
                labels.append(f"{MAPPINGS[mp]}\n{'extrapolated' if ex else 'interpolated'}")
                q99.append(np.quantile(a, .99)); mx.append(a.max())
        y = np.arange(len(labels))
        ax.barh(y + 0.2, mx, height=0.38, color="#84b9f3", label="max")
        ax.barh(y - 0.2, q99, height=0.38, color="#1757ac", label="99th percentile")
        for yi, (a1, a2) in enumerate(zip(mx, q99)):
            ax.text(a1 * 1.1, yi + 0.2, pctf(a1), va="center", fontsize=7, color=ink)
            ax.text(a2 * 1.1, yi - 0.2, pctf(a2), va="center", fontsize=7, color=ink)
        ax.set_xscale("log")
        ax.set_yticks(y, labels)
        ax.xaxis.set_major_formatter(pfmt)
        ax.set_xlabel("|percentage error|")
        ax.set_title(f"{CURVE_INTERPS[ip]} pricing curve", loc="left", color=ink)
        ax.set_xlim(right=max(mx) * 8)
        if ip == 0:
            ax.legend(frameon=False, fontsize=8, loc="lower right")
    fig.suptitle("Linear curve: extrapolated FRTB nodes carry the tail.  Spline curve: the spline's own +/− weights "
                 "dominate, extrapolation adds little", x=0.01, ha="left", color=ink)
    fig.tight_layout()
    fig.savefig(OUT / "fig4_extrapolation_effect.png")
    plt.close(fig)


# ----------------------------------------------------------------------------- main
def main():
    OUT.mkdir(exist_ok=True)
    t0 = time.perf_counter()
    d, p, psets = run()
    t1 = time.perf_counter()
    report, e, ep, kappa, keep, keep_p = analyse(d, p, psets)
    plots(d, p, e, ep, keep, keep_p)
    d["pct_err"] = e
    d["kappa"] = kappa
    pq.write_table(pa.table(d), OUT / "frtb_level.parquet", compression="zstd")
    t2 = time.perf_counter()
    report += f"\n_Runtime: engine {t1 - t0:.1f}s, analysis+plots+IO {t2 - t1:.1f}s._\n"
    (OUT / "report.md").write_text(report)
    print(report)


if __name__ == "__main__":
    main()
