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

# Part 2: random pricing pillars mapped to the FRTB grid (linear only)

`python fd_vs_analytic_mapped.py [--curve-extrap linear|flat]` takes about 15 s. Writes `out_mapped/report.md`,
`fig1..fig4*.png` and `frtb_level.parquet` (~7M rows; gitignored). `--curve-extrap flat` writes `out_mapped_flat/`.

## Setup
- **Everything is linear interpolation with linear extrapolation.** Every target point uses at most two nodes:
  the bracketing pair, or the two end nodes when it is outside the range.
  - Pricing curve: linear in zero rates on 16 random pillar sets, none of them on the FRTB grid.
    They have 6–15 pillars, starting at 0.05–0.4y and ending at 13–67y. Gaps are non-decreasing in tenor,
    as in real curves.
  - **alloc:** each pillar delta is split onto its two bracketing FRTB tenors, or the end pair (extrapolated)
    outside [0.25, 30]y. This is PV01-preserving.
  - **interp:** the pillar sensitivity profile is interpolated/extrapolated at each FRTB tenor, using two
    pillars. This is not PV01-preserving.
- Metric: e = 100·(FD/analytic − 1) %. N = ±1e6 only (e is exactly notional-invariant, see part 1).
  The absolute threshold is quoted per 1mm.

## Results (filter |A|·1bp ≥ 1 per 1mm)
The error at an FRTB tenor is the mapped sum of pillar errors, F_k − A_k ≈ (h/2) Σ_j M_kj G_j. Here
G_j = Σ CF DF t² w_j² always has the sign of the position.
- **No extrapolation anywhere** (all weights in [0,1]): e_k is a convex combination of cash-flow errors.
  So |e_k| ≤ h·T_k/2, i.e. max 0.15%, the same as the grid baseline. Mapping alone does not inflate.
- **Two separate effects of extrapolation:**
  1. Weights > 1 stretch the bound linearly, to (h/2)·t·w. In this sweep that is ≤ 0.9%.
  2. Negative weights create ± mixtures. A_k can nearly cancel while the error term does not, and the
     relative error is amplified by the cancellation index κ = Σ|M| Σ|CF DF t w| / |A_k|. The bound
     |e| ≤ (h/2)·max t|w|·κ is tight.
- **Curve extrapolation** (cash flows beyond the last pillar) is the bigger driver:
  - q99 rises to 1.5–2.1%; max 73% (alloc) and 238% (interp).
  - The errors land on 5–15y, i.e. the tenors that receive the penultimate pillar. That pillar carries
    +w for cash flows inside the range and −w for cash flows beyond it.
- **Mapping extrapolation:**
  - alloc (pillar beyond 30y): max 60% on the 20y tenor.
  - interp (FRTB tenor beyond the last pillar): max 2.7%, and sign(FD − A) ≠ sign(N) in 64% of those cases.
- **Materiality threshold** (max |e| for alloc / interp):

  | Threshold (% of parallel PV01) | alloc | interp |
  |---|---|---|
  | ≥ 1% | 16.5% | 10.9% |
  | ≥ 5% | 6.4% | 2.6% |
  | ≥ 10% | 2.7% | 2.0% |

  With flat curve extrapolation (`out_mapped_flat`) the same rows read 1.6% / 0.5%, 0.6% / 0.15%,
  0.26% / 0.15%.
- **Generator caveat:** gaps that shrink toward the end (e.g. last two pillars 0.09y apart) give
  linear-extrapolation weights of ±58 at 30y, e up to 10⁴ %, and central differences off by 10%.
  Real curve layouts avoid this, so the generator now forces non-decreasing gaps.
