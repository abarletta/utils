# FD(1bp) vs analytic sensitivities: random pricing pillars mapped to the FRTB grid

- Linear interpolation with **flat** extrapolation on the pricing curve; linear interpolation-extrapolation in the mapping. Every target point uses at most two nodes.
- e = 100·(FD/A − 1) %, benchmark A = analytic. Primary filter: |A_k|·1bp ≥ 1 ccy per 1mm notional.
- FRTB-level observations: 7,484,400; pillar-level: 4,037,040. 45 Nelson-Siegel curves × 6 coupons × 2 freqs × 21 maturities × N=±1e6.
- **alloc**: each pillar delta split onto its two bracketing FRTB tenors (end pair, extrapolated, outside [0.25y, 30y]); PV01-preserving. **interp**: sensitivity profile s(τ_j) linearly inter/extrapolated at each FRTB tenor from two pillars; not PV01-preserving. **grid**: pillars = FRTB grid.

## 0. Random pillar sets

| set | n | pillars (y) | FRTB tenors hit by extrapolation: alloc | ... : interp |
|---|---|---|---|---|
| 0 | 10 | 0.2621, 0.5249, 0.8883, 1.5314, 2.2725, 3.295, 4.9051, 6.8179, 9.8485, 13.1133 | - | 0.25 15 20 30 |
| 1 | 11 | 0.2627, 0.4754, 0.7446, 1.3611, 2.7264, 5.7649, 8.8444, 12.2124, 16.1633, 20.6136, 25.4469 | - | 0.25 30 |
| 2 | 14 | 0.0735, 0.1534, 0.2359, 0.3522, 0.4729, 0.6676, 1.1351, 2.277, 3.5296, 6.2239, 10.7601, 16.4793, 25.3932, 43.7472 | 0.25 0.5 20 30 | - |
| 3 | 12 | 0.1141, 0.2713, 0.4563, 0.6768, 1.1679, 1.897, 2.9547, 5.257, 8.6627, 12.532, 16.7503, 24.4013 | 0.25 0.5 | 30 |
| 4 | 10 | 0.2002, 0.4111, 0.7577, 1.3234, 2.3687, 3.652, 5.5157, 9.3686, 13.4418, 21.3646 | 0.25 0.5 | 30 |
| 5 | 12 | 0.1208, 0.2792, 0.6174, 1.0326, 1.5251, 2.4772, 4.6481, 7.5057, 12.5339, 20.3864, 32.6111, 47.5685 | 0.25 0.5 20 30 | - |
| 6 | 6 | 0.3347, 0.8349, 1.8817, 4.1081, 9.2224, 17.3585 | - | 0.25 20 30 |
| 7 | 11 | 0.1096, 0.3653, 0.6401, 0.9832, 1.5545, 2.3128, 4.0365, 6.4329, 9.52, 16.7043, 28.6948 | 0.25 0.5 | 30 |
| 8 | 9 | 0.4048, 0.7116, 1.1601, 2.0872, 3.2387, 4.6795, 7.2107, 13.3535, 21.5168 | - | 0.25 30 |
| 9 | 14 | 0.0731, 0.1109, 0.1706, 0.3144, 0.4931, 0.893, 1.2967, 1.7027, 2.6894, 3.999, 6.7561, 12.4698, 25.9936, 53.0307 | 0.25 0.5 20 30 | - |
| 10 | 10 | 0.1558, 0.413, 0.8652, 1.9754, 3.9119, 8.3619, 14.0201, 23.1069, 32.8806, 48.4832 | 0.25 0.5 20 30 | - |
| 11 | 13 | 0.3847, 0.7471, 1.2653, 2.2003, 3.2658, 4.7113, 6.2229, 9.044, 12.7302, 17.9343, 29.6522, 43.2982, 66.5154 | 20 30 | 0.25 |
| 12 | 9 | 0.0754, 0.2778, 0.5631, 1.1101, 2.4237, 4.4218, 9.0493, 16.6095, 31.9837 | 0.25 0.5 20 30 | - |
| 13 | 10 | 0.0927, 0.2166, 0.3448, 0.6405, 1.2578, 2.5532, 4.3045, 7.0833, 12.0604, 17.901 | 0.25 0.5 | 20 30 |
| 14 | 12 | 0.0551, 0.1855, 0.4082, 0.9301, 1.656, 2.9017, 4.2391, 5.8004, 8.2202, 10.9448, 14.179, 19.4424 | 0.25 0.5 | 20 30 |
| 15 | 15 | 0.0737, 0.1198, 0.1812, 0.3242, 0.5821, 0.8404, 1.1083, 1.6467, 2.4447, 3.5803, 5.2318, 7.156, 10.6468, 16.758, 28.8792 | 0.25 0.5 | 30 |

Curve extrapolation is active for a bond when a cash flow lies before the first or after the last pillar.

## 1. Headline: distribution of |e| (primary filter)

| setup | n | median | q95 | q99 | max | share > 0.1% | share > 1% |
|---|---|---|---|---|---|---|---|
| random pillars, before mapping | 1,577,066 | 0.0077% | 0.0568% | 0.1197% | 0.1499% | 0.0175 | 0.00000 |
| FRTB-grid pillars (no mapping) | 88,040 | 0.0100% | 0.0692% | 0.1323% | 0.1499% | 0.0123 | 0.00000 |
| random pillars → allocation | 1,740,560 | 0.0085% | 0.0753% | 0.1306% | 60.2% | 0.0264 | 0.00012 |
| random pillars → value interpolation | 1,781,944 | 0.0099% | 0.0874% | 0.1379% | 2.651% | 0.0354 | 0.00000 |

Worst cases:

| setup | e | pillars | tenor | maturity | coupon | f | A·1bp | A/par01 | kappa | extrapolation |
|---|---|---|---|---|---|---|---|---|---|---|
| FRTB-grid pillars (no mapping) | -0.1499% | grid | 30y | 30y | 0.000 | 1 | 272 | 1.00e+00 | 1 | no extrapolation |
| random pillars → allocation | -60.2% | set 12 | 20y | 30y | 0.120 | 1 | -1.19 | -1.02e-04 | 2.16e+03 | mapping extrap. only |
| random pillars → value interpolation | 2.651% | set 8 | 30y | 17.5y | 0.120 | 2 | 1.16 | 9.60e-04 | 992 | mapping extrap. only |

## 2. Mechanism: where extrapolation enters

'curve extrap.': the bond has a cash flow outside the pillar range (weights > 1 and < 0 in the pricing curve). 'mapping extrap.': the FRTB tenor's mapping row has a weight < 0 or > 1.

| setup | category | n | median |e| | q99 |e| | max |e| | share sign(FD−A)=sign(N) |
|---|---|---|---|---|---|---|
| random pillars, before mapping | no extrapolation | 1,577,066 | 0.0077% | 0.1197% | 0.1499% | 1.0000 |
| FRTB-grid pillars (no mapping) | no extrapolation | 88,040 | 0.0100% | 0.1323% | 0.1499% | 1.0000 |
| random pillars → allocation | no extrapolation | 1,500,120 | 0.0101% | 0.1287% | 0.1499% | 1.0000 |
| random pillars → allocation | mapping extrap. only | 240,440 | 0.0021% | 0.1799% | 60.2% | 0.9930 |
| random pillars → value interpolation | no extrapolation | 1,618,594 | 0.0094% | 0.1136% | 0.1499% | 1.0000 |
| random pillars → value interpolation | mapping extrap. only | 163,350 | 0.0464% | 0.1881% | 2.651% | 0.5668 |

With all curve and mapping weights in [0, 1], each term of A_k and of FD_k − A_k has the sign of the position: e_k is a convex combination of cash-flow errors and |e_k| ≤ 100·h·T/2 (0.15% at 30y). Weights > 1 stretch that bound by the weight; negative weights produce +/− mixtures: the mapped delta can nearly cancel while the error term does not (relative error amplified by κ), and with negative mapping weights the error term can change sign.

### Cancellation index κ

κ_k = Σ_j|M_kj| Σ_i|CF DF t w_ij| / |A_k| ≥ 1, with equality iff no +/− mixture enters tenor k. It is the sign of the weights that creates mixtures (a weight −0.26 does, a weight 1.8 does not). Two separate effects: weights > 1 (curve extrapolation) raise the no-mixture bound linearly, 100·(h/2)·max t|w| (e.g. t·w = 30·6 → 0.9%); sign mixtures multiply it by κ: |e_k| ≤ 100·(h/2)·max t|w|·κ_k (section 6).

| setup | κ | n | median |e| | q99 |e| | max |e| | median |A_k|/|par01| |
|---|---|---|---|---|---|---|
| random pillars → allocation | 1 (no mixture) | 1,712,092 | 0.0087% | 0.1258% | 0.1499% | 9.45e-02 |
| random pillars → allocation | [1, 1.5) | 22,202 | 0.0028% | 0.1076% | 0.1093% | 2.32e-01 |
| random pillars → allocation | [1.5, 3) | 2,606 | 0.0602% | 0.2043% | 0.2056% | 1.25e-01 |
| random pillars → allocation | [3, 10) | 2,838 | 0.1738% | 0.5237% | 0.5266% | 7.39e-02 |
| random pillars → allocation | [10, 100) | 774 | 0.6844% | 1.996% | 2.022% | 3.03e-02 |
| random pillars → allocation | [100, inf) | 48 | 3.772% | 60.2% | 60.2% | 1.58e-03 |
| random pillars → value interpolation | 1 (no mixture) | 1,683,382 | 0.0094% | 0.1206% | 0.1499% | 1.05e-01 |
| random pillars → value interpolation | [1, 1.5) | 65,266 | 0.0909% | 0.1485% | 0.1497% | 1.18e+00 |
| random pillars → value interpolation | [1.5, 3) | 19,796 | 0.0541% | 0.1279% | 0.1435% | 4.22e-01 |
| random pillars → value interpolation | [3, 10) | 12,210 | 0.0438% | 0.3396% | 0.3396% | 8.31e-02 |
| random pillars → value interpolation | [10, 100) | 1,230 | 0.0747% | 0.5099% | 0.5339% | 8.77e-02 |
| random pillars → value interpolation | [100, inf) | 60 | 0.3323% | 2.651% | 2.651% | 8.81e-03 |

## 3. Sign structure (primary filter)

| setup | position | n | share A>0 | share sign(FD−A)=sign(N) | share e<0 (|FD|<|A|) |
|---|---|---|---|---|---|
| FRTB-grid pillars (no mapping) | long | 44,020 | 0.0000 | 1.0000 | 1.0000 |
| FRTB-grid pillars (no mapping) | short | 44,020 | 1.0000 | 1.0000 | 1.0000 |
| random pillars → allocation | long | 870,280 | 0.0004 | 0.9990 | 0.9995 |
| random pillars → allocation | short | 870,280 | 0.9996 | 0.9990 | 0.9995 |
| random pillars → value interpolation | long | 890,972 | 0.0368 | 0.9603 | 0.9971 |
| random pillars → value interpolation | short | 890,972 | 0.9632 | 0.9603 | 0.9971 |

## 4. By FRTB tenor: max |e| (q99 |e|), primary filter

| tenor | grid | alloc | interp | h·T/2 |
|---|---|---|---|---|
| 0.25y | 0.0013% (0.0012%) | 0.0025% (0.0025%) | 0.0062% (0.0049%) | 0.0013% |
| 0.5y | 0.0025% (0.0025%) | 0.0049% (0.0045%) | 0.0045% (0.0045%) | 0.0025% |
| 1y | 0.0050% (0.0050%) | 0.0099% (0.0081%) | 0.0099% (0.0083%) | 0.0050% |
| 2y | 0.0100% (0.0100%) | 0.0147% (0.0129%) | 0.0206% (0.0139%) | 0.0100% |
| 3y | 0.0150% (0.0150%) | 0.0238% (0.0205%) | 0.0247% (0.0202%) | 0.0150% |
| 5y | 0.0250% (0.0250%) | 0.0477% (0.0393%) | 0.0452% (0.0355%) | 0.0250% |
| 10y | 0.0500% (0.0500%) | 0.1499% (0.0975%) | 0.1499% (0.0999%) | 0.0500% |
| 15y | 0.0750% (0.0750%) | 0.1499% (0.1401%) | 0.1499% (0.1426%) | 0.0750% |
| 20y | 0.0999% (0.0999%) | 60.2% (0.3945%) | 0.1499% (0.1499%) | 0.1000% |
| 30y | 0.1499% (0.1499%) | 0.1499% (0.1499%) | 2.651% (0.2281%) | 0.1500% |

## 5. Max |e| vs threshold

| filter | grid | alloc | interp |
|---|---|---|---|
| abs ≥ 0.01 per 1mm | 0.1499% | 97.0% | 70.1% |
| abs ≥ 0.1 per 1mm | 0.1499% | 97.0% | 16.9% |
| abs ≥ 1 per 1mm | 0.1499% | 60.2% | 2.651% |
| abs ≥ 10 per 1mm | 0.1499% | 3.920% | 0.5339% |
| abs ≥ 100 per 1mm | 0.1499% | 1.569% | 0.1981% |
| rel ≥ 0.0001·|par01| | 0.1499% | 60.2% | 16.9% |
| rel ≥ 0.001·|par01| | 0.1499% | 3.920% | 2.204% |
| rel ≥ 0.01·|par01| | 0.1499% | 1.569% | 0.5099% |
| rel ≥ 0.02·|par01| | 0.1499% | 1.569% | 0.3080% |
| rel ≥ 0.05·|par01| | 0.1499% | 0.5938% | 0.1499% |
| rel ≥ 0.1·|par01| | 0.1499% | 0.2574% | 0.1499% |
| rel ≥ 0.2·|par01| | 0.1499% | 0.1499% | 0.1499% |

## 6. Exactness checks

| setup | max |e − 100(h/2)ΣMG/ΣMA| (pp) | max |e| / bound | max kappa | n roundoff-level | max |e| central diff. |
|---|---|---|---|---|---|
| FRTB-grid pillars (no mapping) | 1.50e-04 | 1.0000 | 1 | 0 | 0.0002% |
| random pillars → allocation | 7.08e-02 | 1.0001 | 2.16e+03 | 0 | 0.0708% |
| random pillars → value interpolation | 1.87e-03 | 1.0001 | 992 | 0 | 0.0019% |

bound = 100·(h/2)·max t|w|·κ_k, κ_k = Σ_j|M_kj| Σ_i|CF DF t w_ij| / |A_k| (=1 without +/− mixtures).

## 7. Ceteris-paribus variability of e

Group by all dimensions except the one moved; median / q95 of range(e)/mean|e| within groups and share of groups where e changes sign. Sample: |A_k| ≥ 1% |par01|.

| setup | factor moved | groups | median range/mean|e| | q95 | share sign change |
|---|---|---|---|---|---|
| random pillars → allocation | NS level | 199,264 | 5.16e-03 | 5.17e-01 | 0.001 |
| random pillars → allocation | NS slope | 323,670 | 2.24e-04 | 4.85e-01 | 0.000 |
| random pillars → allocation | NS curv. | 323,664 | 4.60e-04 | 4.85e-01 | 0.000 |
| random pillars → allocation | coupon | 228,598 | 1.02e-02 | 7.33e-01 | 0.002 |
| random pillars → allocation | freq | 480,358 | 3.96e-03 | 5.29e-01 | 0.000 |
| random pillars → allocation | maturity | 139,500 | 1.44e+00 | 2.16e+00 | 0.006 |
| random pillars → allocation | pillar set | 72,630 | 8.37e-01 | 2.24e+00 | 0.006 |
| random pillars → allocation | node | 250,380 | 1.13e+00 | 1.93e+00 | 0.003 |
| random pillars → value interpolation | NS level | 206,438 | 5.63e-03 | 4.41e-01 | 0.002 |
| random pillars → value interpolation | NS slope | 336,192 | 2.29e-04 | 4.13e-01 | 0.001 |
| random pillars → value interpolation | NS curv. | 336,182 | 4.37e-04 | 4.13e-01 | 0.001 |
| random pillars → value interpolation | coupon | 232,824 | 1.71e-02 | 7.44e-01 | 0.004 |
| random pillars → value interpolation | freq | 500,064 | 3.52e-03 | 4.63e-01 | 0.001 |
| random pillars → value interpolation | maturity | 144,000 | 1.45e+00 | 2.30e+00 | 0.028 |
| random pillars → value interpolation | pillar set | 82,240 | 9.52e-01 | 2.74e+00 | 0.046 |
| random pillars → value interpolation | node | 253,800 | 1.08e+00 | 2.09e+00 | 0.016 |

_Runtime: engine 1.6s, analysis+plots+IO 8.2s._
