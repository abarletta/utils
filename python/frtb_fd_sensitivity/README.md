# Analytical vs 1bp forward-difference node deltas (FRTB GIRR grid)

`python fd_vs_analytic.py` (numpy, scipy, pyarrow, matplotlib). About 5 s. Writes `out/report.md` (all tables), PNGs, and
`out/observations.parquet` (1.36M rows, one per bond × curve × node; gitignored).

## Setup
- Zero curve, continuous compounding, nodes at {0.25, 0.5, 1, 2, 3, 5, 10, 15, 20, 30}y, flat extrapolation.
  The interpolation is linear in the node values, r(t) = Σ_k w_k(t) r_k: either **linear** (w ≥ 0, local) or
  **natural cubic spline** (w can be negative, non-local).
- Bullet bonds (single product): N ∈ ±{1e4, 1e6, 1e8}, c ∈ {0, 1, 2.5, 5, 8, 12}%, f ∈ {1, 2},
  21 maturities in 0.25–30y (front stubs included), 45 Nelson–Siegel curves (node rates from −4% to 11%).
- A_k = −Σ CF DF t w_k (analytic). F_k = [P(r + h e_k) − P(r)]/h with h = 1bp. This is the MAR21.8 definition,
  so in FRTB terms F_k is the reference and A_k is the approximation.

## Results
Exact identity: F_k − A_k = Σ_i CF_i DF_i (e^{−x_i} − 1 + x_i)/h, with x_i = h t_i w_ik. To leading order
this is (h/2) G_k, with G_k = Σ CF DF t² w_k².

1. **Sign.** e^{−x} − 1 + x ≥ 0, so sign(F − A) = sign(N) for every bond, node and interpolation. In other words FD
   is always biased in the "long convexity" direction. Relative error: sign(ε) = sign(N·A). With linear
   interpolation ε < 0 always (FD understates |delta|). With a spline ε > 0 exactly at the nodes where the
   spline flips the delta sign. That is 34% of the node deltas of long bonds.
2. **Linear interpolation, sharp bound.** −h T_k/2 ≤ ε_k ≤ 0. The bound holds exactly on the FRTB grid
   because T_{k+1} ≤ 2T_k. It is attained by a cash flow sitting on the node. Max over the sweep: **1.4985e-3**
   (30y node, 30y zero-coupon bond). This is independent of the threshold.
3. **Spline.** |ε_k| ≤ (h/2) max t|w_k| · κ_k, where κ_k = Σ|CF DF t w_k| / |A_k| is a cancellation index.
   For κ ≫ 1 the relative error blows up (0.44 at κ ≈ 2000) while the absolute error stays O(hG).
   Under any filter the max relative error is set by κ, not by how big the delta is.
4. **Notional.** ε is exactly homogeneous of degree 0 in N, sign included (residual 1e-8 relative, which is
   roundoff). If notional seems to matter, that is a selection effect from an absolute threshold.
5. **Ceteris paribus** (linear case, range of ε relative to |ε|): node and maturity ≈ O(1).
   Frequency up to 0.5, coupon up to 0.2. Curve level ~1e-2, curve slope and curvature ~1e-3.
   The curve values enter only through the DF tilt of the cash-flow weights, so this is a second-order effect.
6. **Central differences** with the same h: max |ε| = 1.5e-6 (linear) and 6.5e-5 (spline), which is
   O(h²) as expected.

---

# Part 2: random pricing pillars mapped to the FRTB grid

`python fd_vs_analytic_mapped.py` takes about 30 s. Writes `out_mapped/report.md`, `fig1..fig4*.png` and
`out_mapped/frtb_level.parquet` (~15M rows; gitignored).

## Setup
- The pricing curve is built on 16 random pillar sets, none of them on the FRTB grid. They run from 5 to 20
  pillars, starting at 0.05–0.6y and ending at 14–63y.
- Gaps are generated multiplicatively, with each adjacent-gap ratio in [1/4, 4] (`MAX_GAP_RATIO`).
- A_j and F_j (1bp) are computed per pillar. The same linear map M then takes both to the FRTB tenors:
  - **alloc:** s_k = Σ_j hat_k(τ_j) s_j, with linear extrapolation for pillars outside [0.25, 30]y.
    This is PV01-preserving.
  - **interp:** s_k = linear interpolation/extrapolation of the profile {(τ_j, s_j)} at T_k.
    This is not PV01-preserving: the level depends on how dense the pillars are.
- Metric: e = 100·(FD/analytic − 1) %. N = ±1e6 only (e is exactly notional-invariant, see part 1).
  The absolute threshold is quoted per 1mm.

## Results (primary filter |A_k|·1bp ≥ 1 per 1mm)
F_k − A_k ≈ (h/2) Σ_j M_kj G_j, with G_j of the sign of N for every j, and A_k = Σ_j M_kj A_j.
- **Linear curve, interpolated nodes** (all M_kj in [0,1]): e_k is a convex combination of pillar errors.
  It stays within the pillar bound h·T/2, so max |e| = 0.15%. No inflation.
- **Linear curve, extrapolated nodes** (M_kj < 0 or > 1): mixed signs, κ up to 2300.
  - alloc: max |e| = 1.6% (20y node, from a 63y pillar).
  - interp: max |e| = 4.3% (30y node), and sign(FD − A) ≠ sign(N) in 37% of these nodes.
- **Spline curve:** the spline's own ± weights already give 11% (grid pillars) and 72% (random pillars,
  before mapping). Mapping lifts the max to 60–95% and the q99 from 0.33% to 0.6–0.7%.
  Extrapolated nodes are *not* the worst in this case.
- With a materiality threshold of ≥ 5% of the bond's parallel PV01, max |e| is 0.2–0.7% (linear) and
  about 3% (spline).
- **Ill-conditioning warning:** without the gap-ratio constraint (log-uniform pillars, gap ratio up to 90),
  natural-spline weights reach 19, and e reaches 460% before mapping and 5000% after. Even the central
  difference is then off by 2.6%, because h·t·|w| is no longer small.
