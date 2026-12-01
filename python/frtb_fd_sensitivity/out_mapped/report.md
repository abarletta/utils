# FD(1bp) vs analytic sensitivities: random pricing pillars mapped to the FRTB grid

- Percentage error e = 100·(FD/A − 1) %, benchmark A = analytic. Primary filter: |A_k|·1bp ≥ 1 ccy per 1mm notional (scale linearly for other notionals; e itself is notional-invariant).
- FRTB-level observations: 14,968,800; pillar-level: 9,344,160. Curves: 45 Nelson-Siegel; bonds: 6 coupons × 2 freqs × 21 maturities × N=±1e6.
- Mappings: **alloc** splits each pillar delta onto the two neighbouring FRTB nodes (linear hat weights, linear extrapolation for pillars outside [0.25y, 30y]; PV01-preserving). **interp** linearly interpolates/extrapolates the pillar sensitivity profile s(τ_j) at each FRTB tenor (not PV01-preserving: level depends on pillar density). **grid** = original study (pillars on the FRTB grid).

## 0. Random pillar sets

| set | n | pillars (y) | FRTB nodes hit by extrapolation: alloc | ... : interp |
|---|---|---|---|---|
| 0 | 13 | 0.0937, 0.2861, 0.9891, 1.4448, 1.8822, 2.0873, 2.8219, 4.0478, 5.2569, 9.1323, 13.2436, 22.3232, 41.3728 | 0.25 0.5 20 30 | - |
| 1 | 11 | 0.1626, 0.4406, 1.2096, 2.7726, 3.9664, 6.0802, 7.7797, 9.5273, 12.0862, 20.7108, 40.6371 | 0.25 0.5 20 30 | - |
| 2 | 16 | 0.5256, 2.0321, 5.5771, 12.0741, 17.2404, 19.7779, 21.3527, 21.8744, 22.6613, 23.2985, 23.7407, 23.9094, 24.1847, 24.6726, 24.8441, 24.9318 | - | 0.25 0.5 30 |
| 3 | 13 | 0.3824, 0.5936, 0.6935, 0.9852, 1.505, 2.9218, 3.9324, 4.3344, 5.1001, 6.2907, 8.6012, 13.6463, 21.1854 | - | 0.25 30 |
| 4 | 12 | 0.2904, 1.1221, 2.5843, 6.7117, 9.5728, 10.4401, 11.8465, 13.9391, 15.1682, 15.6478, 16.4451, 18.4949 | - | 0.25 20 30 |
| 5 | 12 | 0.5624, 1.1657, 1.4095, 2.1007, 2.5142, 3.7174, 8.054, 9.4606, 13.0227, 17.3314, 19.1424, 24.7502 | - | 0.25 0.5 30 |
| 6 | 17 | 0.301, 0.6308, 0.8626, 1.2687, 1.5988, 2.1739, 2.6408, 3.9074, 6.0823, 7.4659, 8.7474, 9.8156, 11.635, 14.1464, 15.9819, 21.8763, 23.5043 | - | 0.25 30 |
| 7 | 10 | 0.5111, 0.8825, 1.5707, 1.8784, 2.1955, 3.4553, 6.978, 15.9047, 25.6934, 63.18 | 20 30 | 0.25 0.5 |
| 8 | 18 | 0.0526, 0.0915, 0.1138, 0.1222, 0.1287, 0.1486, 0.1956, 0.2197, 0.2856, 0.4249, 0.634, 1.3027, 2.5025, 6.1723, 7.3844, 9.7715, 17.6366, 22.2535 | 0.25 0.5 | 30 |
| 9 | 18 | 0.057, 0.1116, 0.216, 0.2873, 0.3507, 0.5058, 1.0348, 1.7918, 2.0973, 2.861, 3.4525, 5.202, 6.1586, 7.1634, 8.7892, 11.9127, 16.5259, 26.2128 | 0.25 0.5 | 30 |
| 10 | 7 | 0.4012, 1.5365, 4.8141, 6.389, 11.6122, 21.787, 26.0579 | - | 0.25 30 |
| 11 | 11 | 0.3299, 0.7962, 1.0857, 1.4774, 2.7456, 4.5672, 6.7196, 7.6288, 11.028, 12.0034, 14.1394 | - | 0.25 15 20 30 |
| 12 | 6 | 0.4012, 1.5974, 2.8563, 5.5093, 11.3446, 16.9743 | - | 0.25 20 30 |
| 13 | 7 | 0.3873, 0.7601, 2.0494, 5.3266, 7.761, 11.4298, 16.0338 | - | 0.25 20 30 |
| 14 | 20 | 0.2935, 1.0897, 1.4646, 2.1762, 4.4118, 9.0428, 10.6014, 11.5188, 14.4047, 16.2474, 17.7238, 18.4649, 19.6385, 21.3222, 24.4696, 25.4827, 27.1517, 28.7986, 31.9288, 33.0072 | 20 30 | 0.25 |
| 15 | 5 | 0.5144, 0.9444, 2.1344, 6.1607, 21.3669 | - | 0.25 0.5 30 |

## 1. Headline: distribution of |e| (primary filter)

| setup | n | median | q95 | q99 | max | share > 0.1% | share > 1% |
|---|---|---|---|---|---|---|---|
| random pillars, pre-mapping / linear | 1,665,146 | 0.0095% | 0.0641% | 0.1231% | 0.1499% | 0.0164 | 0.0000 |
| FRTB-grid pillars (no mapping) / linear | 88,040 | 0.0100% | 0.0692% | 0.1323% | 0.1499% | 0.0123 | 0.0000 |
| random pillars + allocation / linear | 1,755,470 | 0.0088% | 0.0750% | 0.1336% | 1.565% | 0.0298 | 0.0001 |
| random pillars + value interpolation / linear | 1,909,186 | 0.0092% | 0.0845% | 0.1368% | 4.291% | 0.0330 | 0.0000 |
| random pillars, pre-mapping / spline | 2,620,724 | 0.0065% | 0.1120% | 0.3280% | 71.9% | 0.0599 | 0.0022 |
| FRTB-grid pillars (no mapping) / spline | 133,114 | 0.0078% | 0.1163% | 0.3571% | 11.0% | 0.0642 | 0.0023 |
| random pillars + allocation / spline | 2,122,332 | 0.0190% | 0.1765% | 0.6664% | 94.9% | 0.1284 | 0.0065 |
| random pillars + value interpolation / spline | 2,389,786 | 0.0137% | 0.1683% | 0.6113% | 60.2% | 0.1173 | 0.0056 |

Worst cases:

| setup | e | pillars | node | maturity | coupon | f | A·1bp | A/par01 | kappa | node extrapolated |
|---|---|---|---|---|---|---|---|---|---|---|
| FRTB-grid pillars (no mapping) / linear | -0.1499% | grid | 30y | 30y | 0.000 | 1 | 272 | 1.00e+00 | 1 | False |
| random pillars + allocation / linear | -1.565% | set 7 | 20y | 30y | 0.010 | 1 | 141 | 2.68e-02 | 26.6 | True |
| random pillars + value interpolation / linear | -4.291% | set 8 | 30y | 20y | 0.080 | 1 | -1.21 | -6.38e-04 | 2.32e+03 | True |
| FRTB-grid pillars (no mapping) / spline | 11.0% | grid | 10y | 17.5y | 0.050 | 2 | -1.25 | -5.21e-04 | 425 | False |
| random pillars + allocation / spline | -94.9% | set 10 | 5y | 17.5y | 0.120 | 1 | 1.13 | 2.36e-04 | 2.81e+03 | False |
| random pillars + value interpolation / spline | -60.2% | set 0 | 10y | 20y | 0.080 | 1 | 1.06 | 2.57e-04 | 1.48e+03 | False |

## 2. Mechanism: extrapolated vs interpolated FRTB nodes

'extrapolated' = the node's mapping row has a weight < 0 or > 1 (a pillar outside the FRTB range in alloc; an FRTB tenor outside the pillar range in interp).

| setup | node | n | median |e| | q99 |e| | max |e| | share sign(FD−A)=sign(N) | share kappa>1 |
|---|---|---|---|---|---|---|---|
| random pillars + allocation / linear | interpolated | 1,648,792 | 0.0088% | 0.1320% | 0.1499% | 1.0000 | 0.000 |
| random pillars + allocation / linear | extrapolated | 106,678 | 0.0023% | 0.2045% | 1.565% | 1.0000 | 0.090 |
| random pillars + value interpolation / linear | interpolated | 1,593,912 | 0.0096% | 0.1096% | 0.1499% | 1.0000 | 0.000 |
| random pillars + value interpolation / linear | extrapolated | 315,274 | 0.0039% | 0.1499% | 4.291% | 0.6287 | 0.654 |
| random pillars + allocation / spline | interpolated | 1,958,438 | 0.0197% | 0.7193% | 94.9% | 1.0000 | 0.846 |
| random pillars + allocation / spline | extrapolated | 163,894 | 0.0099% | 0.3386% | 0.8128% | 0.9934 | 0.909 |
| random pillars + value interpolation / spline | interpolated | 1,886,776 | 0.0180% | 0.7111% | 60.2% | 1.0000 | 0.914 |
| random pillars + value interpolation / spline | extrapolated | 503,010 | 0.0021% | 0.1785% | 6.492% | 0.4161 | 0.792 |

With a linear pricing curve and only non-negative mapping weights, every term in both A_k and FD_k − A_k has the sign of the position: e_k is a convex combination of pillar errors and cannot exceed the pillar-level maximum (≈ h·τ_max/2). Negative weights (extrapolation) or non-local pricing weights (spline) create the +/− mixtures: the mapped delta can nearly cancel while the mapped convexity term does not, and the convexity term itself can change sign, breaking the sign rule sign(FD−A)=sign(N).

## 3. Sign structure (primary filter)

| setup | position | n | share A>0 | share sign(FD−A)=sign(N) | share e<0 (|FD|<|A|) |
|---|---|---|---|---|---|
| FRTB-grid pillars (no mapping) / linear | long | 44,020 | 0.0000 | 1.0000 | 1.0000 |
| FRTB-grid pillars (no mapping) / linear | short | 44,020 | 1.0000 | 1.0000 | 1.0000 |
| random pillars + allocation / linear | long | 877,735 | 0.0000 | 1.0000 | 1.0000 |
| random pillars + allocation / linear | short | 877,735 | 1.0000 | 1.0000 | 1.0000 |
| random pillars + value interpolation / linear | long | 954,593 | 0.0533 | 0.9387 | 0.9920 |
| random pillars + value interpolation / linear | short | 954,593 | 0.9467 | 0.9387 | 0.9920 |
| FRTB-grid pillars (no mapping) / spline | long | 66,557 | 0.3521 | 1.0000 | 0.6479 |
| FRTB-grid pillars (no mapping) / spline | short | 66,557 | 0.6479 | 1.0000 | 0.6479 |
| random pillars + allocation / spline | long | 1,061,166 | 0.2153 | 0.9995 | 0.7842 |
| random pillars + allocation / spline | short | 1,061,166 | 0.7847 | 0.9995 | 0.7842 |
| random pillars + value interpolation / spline | long | 1,194,893 | 0.2692 | 0.8771 | 0.7546 |
| random pillars + value interpolation / spline | short | 1,194,893 | 0.7308 | 0.8771 | 0.7546 |

Long/short rows are mirror images (homogeneity). Exceptions to sign(FD−A)=sign(N) in the 'grid' rows are roundoff-level (see original study); in mapped rows they are structural (negative weights).

## 4. By FRTB node: max |e| (q99 |e|), primary filter

| node | grid/linear | alloc/linear | interp/linear | grid/spline | alloc/spline | interp/spline |
|---|---|---|---|---|---|---|
| 0.25y | 0.0013% (0.0012%) | 0.0027% (0.0026%) | 0.0963% (0.0341%) | 0.0080% (0.0054%) | 0.7231% (0.2235%) | 0.9777% (0.1348%) |
| 0.5y | 0.0025% (0.0025%) | 0.0049% (0.0048%) | 0.0314% (0.0087%) | 0.0563% (0.0229%) | 1.078% (0.1230%) | 0.7730% (0.1785%) |
| 1y | 0.0050% (0.0050%) | 0.0087% (0.0083%) | 0.0118% (0.0105%) | 0.2829% (0.0753%) | 2.431% (0.2577%) | 3.339% (0.2697%) |
| 2y | 0.0100% (0.0100%) | 0.0142% (0.0130%) | 0.0220% (0.0134%) | 1.054% (0.1140%) | 54.9% (1.332%) | 21.0% (1.063%) |
| 3y | 0.0150% (0.0150%) | 0.0220% (0.0200%) | 0.0374% (0.0315%) | 2.849% (0.9295%) | 46.0% (0.6451%) | 18.8% (1.080%) |
| 5y | 0.0250% (0.0250%) | 0.0485% (0.0369%) | 0.0374% (0.0348%) | 9.682% (0.6418%) | 94.9% (1.325%) | 58.1% (0.7054%) |
| 10y | 0.0500% (0.0500%) | 0.1499% (0.0874%) | 0.1499% (0.0800%) | 11.0% (0.4271%) | 70.3% (2.063%) | 60.2% (1.763%) |
| 15y | 0.0750% (0.0750%) | 0.1499% (0.1411%) | 0.1499% (0.1425%) | 6.573% (0.9646%) | 71.9% (0.3755%) | 43.7% (1.046%) |
| 20y | 0.0999% (0.0999%) | 1.565% (0.2254%) | 0.1499% (0.1499%) | 0.1203% (0.1203%) | 0.5503% (0.3578%) | 1.047% (0.2786%) |
| 30y | 0.1499% (0.1499%) | 0.1499% (0.1499%) | 4.291% (0.1549%) | 0.1499% (0.1499%) | 20.0% (0.7653%) | 6.492% (0.2744%) |

## 5. Max |e| vs threshold

Absolute (per 1mm notional) and relative to the bond's parallel PV01 (|A_k| ≥ α·|Σ_j A_j|; notional-invariant).

| filter | grid/linear | alloc/linear | interp/linear | grid/spline | alloc/spline | interp/spline |
|---|---|---|---|---|---|---|
| abs ≥ 0.01 | 0.1499% | 1.565% | 33.1% | 43.5% | 931.1% | 1594.0% |
| abs ≥ 0.1 | 0.1499% | 1.565% | 33.1% | 43.5% | 562.4% | 625.0% |
| abs ≥ 1 | 0.1499% | 1.565% | 4.291% | 11.0% | 94.9% | 60.2% |
| abs ≥ 10 | 0.1499% | 1.565% | 0.3901% | 2.128% | 45.2% | 36.8% |
| abs ≥ 100 | 0.1499% | 1.565% | 0.1691% | 0.9703% | 8.497% | 7.889% |
| rel ≥ 0.0001 | 0.1499% | 1.565% | 11.1% | 43.5% | 222.3% | 106.8% |
| rel ≥ 0.001 | 0.1499% | 1.565% | 2.308% | 6.573% | 45.2% | 43.7% |
| rel ≥ 0.01 | 0.1499% | 1.565% | 0.3802% | 2.099% | 19.1% | 11.0% |
| rel ≥ 0.02 | 0.1499% | 1.565% | 0.3802% | 0.5252% | 8.497% | 4.920% |
| rel ≥ 0.05 | 0.1499% | 0.7012% | 0.2007% | 0.3742% | 2.920% | 2.543% |
| rel ≥ 0.1 | 0.1499% | 0.3383% | 0.1691% | 0.2141% | 1.272% | 1.298% |
| rel ≥ 0.2 | 0.1499% | 0.1499% | 0.1691% | 0.1499% | 0.6854% | 0.7150% |

## 6. Exactness checks

| setup | max |e − 100(h/2)ΣMG/ΣMA| (pp) | max |e| / bound | max kappa | n roundoff-level | max |e| central diff. |
|---|---|---|---|---|---|
| FRTB-grid pillars (no mapping) / linear | 1.50e-04 | 1.0000 | 1 | 0 | 0.0002% |
| random pillars + allocation / linear | 1.54e-03 | 1.0002 | 26.6 | 0 | 0.0015% |
| random pillars + value interpolation / linear | 4.40e-03 | 1.0004 | 2.32e+03 | 76 | 0.0044% |
| FRTB-grid pillars (no mapping) / spline | 2.16e-03 | 1.0003 | 559 | 0 | 0.0022% |
| random pillars + allocation / spline | 1.38e-02 | 1.0010 | 2.81e+03 | 0 | 0.0138% |
| random pillars + value interpolation / spline | 1.08e-02 | 1.0000 | 5.19e+03 | 3,650 | 0.0108% |

bound = 100·(h/2)·max t|w|·κ_k with κ_k = Σ_j|M_kj| Σ_i|CF DF t w_ij| / |A_k| (first order). The leading term reproduces e to O(h²): the error is deterministic truncation, amplified by cancellation κ.

## 7. Ceteris-paribus variability of e

Group by all dimensions except the one moved; report median / q95 of range(e)/mean|e| within groups, and the share of groups where e changes sign. Sample: |A_k| ≥ 1% |par01|.

| setup | factor moved | groups | median range/mean|e| | q95 | share sign change |
|---|---|---|---|---|---|
| random pillars + allocation / linear | NS level | 201,588 | 4.53e-03 | 4.04e-01 | 0.000 |
| random pillars + allocation / linear | NS slope | 328,542 | 2.62e-04 | 3.88e-01 | 0.000 |
| random pillars + allocation / linear | NS curv. | 328,510 | 4.37e-04 | 3.88e-01 | 0.000 |
| random pillars + allocation / linear | coupon | 228,862 | 9.73e-03 | 6.94e-01 | 0.000 |
| random pillars + allocation / linear | freq | 489,534 | 4.49e-03 | 4.40e-01 | 0.000 |
| random pillars + allocation / linear | maturity | 135,000 | 1.38e+00 | 2.19e+00 | 0.000 |
| random pillars + allocation / linear | pillar set | 82,358 | 8.63e-01 | 2.07e+00 | 0.000 |
| random pillars + allocation / linear | node | 255,600 | 1.09e+00 | 1.84e+00 | 0.000 |
| random pillars + value interpolation / linear | NS level | 219,524 | 5.29e-03 | 2.69e-01 | 0.001 |
| random pillars + value interpolation / linear | NS slope | 357,672 | 2.84e-04 | 2.44e-01 | 0.000 |
| random pillars + value interpolation / linear | NS curv. | 357,670 | 4.24e-04 | 2.43e-01 | 0.000 |
| random pillars + value interpolation / linear | coupon | 248,684 | 1.12e-02 | 6.32e-01 | 0.005 |
| random pillars + value interpolation / linear | freq | 532,150 | 3.78e-03 | 3.32e-01 | 0.001 |
| random pillars + value interpolation / linear | maturity | 142,244 | 1.44e+00 | 2.84e+00 | 0.049 |
| random pillars + value interpolation / linear | pillar set | 103,384 | 1.06e+00 | 2.52e+00 | 0.049 |
| random pillars + value interpolation / linear | node | 248,084 | 1.06e+00 | 2.11e+00 | 0.030 |
| random pillars + allocation / spline | NS level | 245,090 | 1.14e-02 | 9.24e-01 | 0.021 |
| random pillars + allocation / spline | NS slope | 401,996 | 5.27e-04 | 6.55e-01 | 0.016 |
| random pillars + allocation / spline | NS curv. | 402,020 | 8.39e-04 | 6.56e-01 | 0.016 |
| random pillars + allocation / spline | coupon | 264,092 | 7.06e-02 | 2.47e+00 | 0.069 |
| random pillars + allocation / spline | freq | 600,918 | 2.53e-03 | 7.19e-01 | 0.016 |
| random pillars + allocation / spline | maturity | 135,000 | 2.82e+00 | 6.18e+00 | 0.624 |
| random pillars + allocation / spline | pillar set | 116,734 | 3.52e+00 | 8.63e+00 | 0.572 |
| random pillars + allocation / spline | node | 257,580 | 2.21e+00 | 4.85e+00 | 0.523 |
| random pillars + value interpolation / spline | NS level | 280,702 | 1.27e-02 | 1.00e+00 | 0.024 |
| random pillars + value interpolation / spline | NS slope | 460,286 | 6.19e-04 | 6.84e-01 | 0.020 |
| random pillars + value interpolation / spline | NS curv. | 460,286 | 9.95e-04 | 6.90e-01 | 0.020 |
| random pillars + value interpolation / spline | coupon | 299,912 | 7.46e-02 | 2.68e+00 | 0.069 |
| random pillars + value interpolation / spline | freq | 687,866 | 2.76e-03 | 7.86e-01 | 0.021 |
| random pillars + value interpolation / spline | maturity | 142,650 | 3.31e+00 | 7.13e+00 | 0.752 |
| random pillars + value interpolation / spline | pillar set | 128,668 | 3.99e+00 | 1.06e+01 | 0.784 |
| random pillars + value interpolation / spline | node | 256,154 | 2.57e+00 | 6.11e+00 | 0.580 |

_Runtime: engine 3.9s, analysis+plots+IO 24.7s._
