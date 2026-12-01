# Analytical vs 1bp forward-difference node sensitivities (FRTB GIRR grid)

- Observations (bond x curve x node): **1,360,800**; bonds x curves: 136,080; exactly-zero analytic sensitivities (node not touched): 530,820
- Bump h = 0.0001; relative error eps = (FD - A)/A; primary filter |A|*1bp >= 1 ccy
- Sweep: notional [-100000000.0, -1000000.0, -10000.0, 10000.0, 1000000.0, 100000000.0], coupon [0.0, 0.01, 0.025, 0.05, 0.08, 0.12], freq [1, 2], 21 maturities in [0.25, 30.0], 45 Nelson-Siegel curves (b0 [-0.01, 0.0, 0.02, 0.04, 0.08], b1 [-0.03, 0.0, 0.03], b2 [-0.03, 0.0, 0.03], tau 2.0); node zero rates span [-0.0399, 0.1099]

- FD exactly zero where A == 0: True

## 1. Maximum relative error (primary filter)

| interp | n kept | max abs eps | mean abs eps | q99 abs eps | argmax |
|---|---|---|---|---|---|
| linear | 218,118 | 1.4985e-03 | 2.1002e-04 | 1.3623e-03 | T=30, c=0, f=1, N=-1e+08, node=30y, b=(0.02,-0.03,-0.03), A*1bp=1.856e+05, A/par=1.00e+00 |
| spline | 342,118 | 4.3542e-01 | 3.7559e-04 | 3.7418e-03 | T=25, c=0.08, f=1, N=-1e+08, node=15y, b=(0.08,-0.03,-0.03), A*1bp=56.14, A/par=4.57e-04 |

## 2. Sign structure

| interp | position | n | share A>0 | share sign(FD-A)=sign(N) | share eps<0 | share |FD|<|A| |
|---|---|---|---|---|---|---|
| linear | long | 109,059 | 0.0000 | 1.0000 | 1.0000 | 1.0000 |
| linear | short | 109,059 | 1.0000 | 1.0000 | 1.0000 | 1.0000 |
| spline | long | 171,059 | 0.3404 | 0.9994 | 0.6590 | 0.6590 |
| spline | short | 171,059 | 0.6596 | 0.9994 | 0.6590 | 0.6590 |

Exceptions to sign(FD-A)=sign(N): 220. Exact identity FD-A = sum CF DF (e^-x - 1 + x)/h forbids them, so they must be roundoff: max |eps| among them = 1.15e-08, max |FD-A| / (u|P|/h) = 1.3 (u = unit roundoff).

Theory: G_k = sum CF DF t^2 w^2 has the sign of N for any interpolation, so FD - A ~ (h/2) G_k has the sign of the position; eps has the sign of N*A, i.e. eps < 0 wherever the node delta has the 'natural' sign (long bond, A<0) and eps > 0 at nodes where interpolation flips it.

## 3. Error decomposition: exact vs Taylor prediction

| interp | max |eps - (h/2)G/A| | max rel. residual of 1st order | max |eps - 2nd order| |
|---|---|---|---|
| linear | 1.499e-06 | 1.000e-03 | 2.043e-09 |
| spline | 6.544e-05 | 1.599e+02 | 7.713e-08 |

The leading term (h/2) G_k/A_k explains eps to O(h t); the 2nd-order term closes it to roundoff. So eps is a deterministic, closed-form function of the cash-flow/weight profile -- it is truncation error, not noise.

Reference, central difference (same h):

| interp | max |eps_central| | max |eps_forward| |
|---|---|---|
| linear | 1.500e-06 | 1.499e-03 |
| spline | 6.545e-05 | 4.354e-01 |

## 4. Linear interpolation: closed-form bound

With w_ik in [0,1] and CF_i > 0: eps_k = -sum_i q_i psi(h t_i w_ik), q_i ∝ CF_i DF_i t_i w_ik >= 0, psi(x) = (e^{-x} - 1 + x)/x in [0, x/2]. Hence -(h/2) max_i t_i w_ik <= eps_k <= 0 exactly, and on the FRTB grid max_t t w_k(t) = T_k (T_{k+1} <= 2 T_k everywhere), so |eps_k| <= h T_k / 2.

| node | n (all, unfiltered) | max |eps| | h T_k / 2 | max(|eps| - bound) | max excess / roundoff scale | max eps |
|---|---|---|---|---|---|---|
| 0.25 | 14,580 | 1.250105e-05 | 1.250000e-05 | +1.1e-09 | 1.2 | -8.00e-06 |
| 0.5 | 39,420 | 2.500045e-05 | 2.500000e-05 | +4.5e-10 | 0.9 | -3.00e-06 |
| 1 | 50,220 | 4.999857e-05 | 5.000000e-05 | -1.4e-09 | below bound | -1.87e-05 |
| 2 | 44,820 | 9.999344e-05 | 1.000000e-04 | -6.6e-09 | below bound | -1.95e-05 |
| 3 | 39,420 | 1.499850e-04 | 1.500000e-04 | -1.5e-08 | below bound | -9.35e-05 |
| 5 | 35,100 | 2.499583e-04 | 2.500000e-04 | -4.2e-08 | below bound | -9.86e-05 |
| 10 | 29,700 | 4.998334e-04 | 5.000000e-04 | -1.7e-07 | below bound | -9.50e-05 |
| 15 | 17,820 | 7.496251e-04 | 7.500000e-04 | -3.7e-07 | below bound | -2.32e-04 |
| 20 | 12,420 | 9.993337e-04 | 1.000000e-03 | -6.7e-07 | below bound | -4.18e-04 |
| 30 | 6,480 | 1.498501e-03 | 1.500000e-03 | -1.5e-06 | below bound | -5.69e-04 |

Any positive excess is O(1) in units of the roundoff scale u|P|/(h|A|) (u = 2^-53), i.e. the bound holds to machine precision. The bound is attained by a cash flow sitting exactly on the node (zero-coupon bond maturing at T_k): eps = -(e^{-hT_k} - 1 + hT_k)/(hT_k) ~ -hT_k/2 + (hT_k)^2/6.

## 4b. Any interpolation: bound via the cancellation index

kappa_k = sum_i |CF_i DF_i t_i w_ik| / |A_k| >= 1 (=1 iff no sign change in w_ik over the bond's cash flows). To first order |eps_k| <= (h/2) max_i t_i|w_ik| * kappa_k. With local, non-negative weights kappa = 1 and the error is O(h T); with non-local weights the node delta can be a near-cancelling sum and the relative error is amplified by kappa while the absolute error stays O(h G).

| interp | max kappa | share kappa>1 | n roundoff-level (|eps| < 1e3 u|P|/(h|A|)) | max |eps| / bound (rest) | corr(log|eps|, log bound) |
|---|---|---|---|---|---|
| linear | 1.000e+00 | 0.000 | 0 | 1.0007 | 0.993 |
| spline | 2.465e+03 | 0.722 | 11,335 | 1.0017 | 0.986 |

Roundoff-level observations are tiny node weights (|eps| ~ 1e-8): FD there is noise at the level of u|P|/h, irrelevant in magnitude. Excess of the ratio above 1 is the O(h t) second-order term.

## 5a. Dependence on each dimension -- linear (primary filter, n=218,118)

**node**

| node | n | max abs eps | mean eps | min eps | max eps | share eps<0 |
|---|---|---|---|---|---|---|
| 0.25y | 7,948 | 1.250e-05 | -1.095e-05 | -1.250e-05 | -8.000e-06 | 1.000 |
| 0.5y | 21,846 | 2.500e-05 | -2.128e-05 | -2.500e-05 | -2.998e-06 | 1.000 |
| 1y | 31,756 | 5.000e-05 | -4.353e-05 | -5.000e-05 | -1.875e-05 | 1.000 |
| 2y | 31,072 | 9.999e-05 | -7.732e-05 | -9.999e-05 | -1.950e-05 | 1.000 |
| 3y | 29,520 | 1.500e-04 | -1.168e-04 | -1.500e-04 | -9.350e-05 | 1.000 |
| 5y | 31,712 | 2.500e-04 | -1.912e-04 | -2.500e-04 | -9.857e-05 | 1.000 |
| 10y | 28,360 | 4.998e-04 | -3.013e-04 | -4.998e-04 | -9.504e-05 | 1.000 |
| 15y | 17,124 | 7.496e-04 | -4.896e-04 | -7.496e-04 | -2.315e-04 | 1.000 |
| 20y | 12,300 | 9.993e-04 | -6.925e-04 | -9.993e-04 | -4.179e-04 | 1.000 |
| 30y | 6,480 | 1.499e-03 | -1.005e-03 | -1.499e-03 | -5.694e-04 | 1.000 |

**maturity**

| maturity | n | max abs eps | mean eps | min eps | max eps | share eps<0 |
|---|---|---|---|---|---|---|
| 0.25 | 2,160 | 1.250e-05 | -1.250e-05 | -1.250e-05 | -1.250e-05 | 1.000 |
| 0.4 | 4,320 | 1.200e-05 | -1.000e-05 | -1.200e-05 | -8.000e-06 | 1.000 |
| 0.5 | 2,160 | 2.500e-05 | -2.500e-05 | -2.500e-05 | -2.500e-05 | 1.000 |
| 0.75 | 4,888 | 1.875e-05 | -1.802e-05 | -1.875e-05 | -1.250e-05 | 1.000 |
| 1 | 3,490 | 5.000e-05 | -4.484e-05 | -5.000e-05 | -2.500e-05 | 1.000 |
| 1.3 | 6,740 | 4.550e-05 | -2.507e-05 | -4.550e-05 | -2.998e-06 | 1.000 |
| 2 | 5,606 | 9.999e-05 | -7.476e-05 | -9.999e-05 | -2.500e-05 | 1.000 |
| 2.7 | 9,178 | 9.449e-05 | -5.288e-05 | -9.449e-05 | -9.999e-06 | 1.000 |
| 3 | 7,406 | 1.500e-04 | -9.985e-05 | -1.500e-04 | -2.500e-05 | 1.000 |
| 4 | 10,646 | 1.075e-04 | -8.547e-05 | -1.075e-04 | -2.500e-05 | 1.000 |
| 5 | 9,206 | 2.500e-04 | -1.385e-04 | -2.500e-04 | -2.500e-05 | 1.000 |
| 6.5 | 13,230 | 2.275e-04 | -1.100e-04 | -2.275e-04 | -2.500e-05 | 1.000 |
| 7 | 12,446 | 2.125e-04 | -1.290e-04 | -2.125e-04 | -2.500e-05 | 1.000 |
| 8.3 | 14,040 | 2.738e-04 | -1.258e-04 | -2.738e-04 | -2.998e-06 | 1.000 |
| 10 | 11,422 | 4.998e-04 | -2.168e-04 | -4.998e-04 | -2.500e-05 | 1.000 |
| 12 | 14,662 | 3.659e-04 | -1.942e-04 | -3.659e-04 | -2.500e-05 | 1.000 |
| 15 | 13,854 | 7.496e-04 | -2.956e-04 | -7.496e-04 | -2.500e-05 | 1.000 |
| 17.5 | 17,878 | 4.866e-04 | -2.541e-04 | -4.866e-04 | -2.500e-05 | 1.000 |
| 20 | 16,322 | 9.993e-04 | -3.760e-04 | -9.993e-04 | -2.500e-05 | 1.000 |
| 25 | 19,562 | 7.106e-04 | -3.642e-04 | -7.106e-04 | -2.500e-05 | 1.000 |
| 30 | 18,902 | 1.499e-03 | -4.970e-04 | -1.499e-03 | -2.500e-05 | 1.000 |

**coupon**

| coupon | n | max abs eps | mean eps | min eps | max eps | share eps<0 |
|---|---|---|---|---|---|---|
| 0.000 | 15,532 | 1.499e-03 | -2.965e-04 | -1.499e-03 | -8.000e-06 | 1.000 |
| 0.010 | 35,542 | 1.477e-03 | -2.142e-04 | -1.477e-03 | -2.998e-06 | 1.000 |
| 0.025 | 39,162 | 1.447e-03 | -2.070e-04 | -1.447e-03 | -2.999e-06 | 1.000 |
| 0.050 | 41,768 | 1.406e-03 | -2.018e-04 | -1.406e-03 | -2.999e-06 | 1.000 |
| 0.080 | 42,786 | 1.366e-03 | -1.996e-04 | -1.366e-03 | -3.000e-06 | 1.000 |
| 0.120 | 43,328 | 1.324e-03 | -1.966e-04 | -1.324e-03 | -3.000e-06 | 1.000 |

**freq**

| freq | n | max abs eps | mean eps | min eps | max eps | share eps<0 |
|---|---|---|---|---|---|---|
| 1 | 104,514 | 1.499e-03 | -2.200e-04 | -1.499e-03 | -2.998e-06 | 1.000 |
| 2 | 113,604 | 1.499e-03 | -2.008e-04 | -1.499e-03 | -8.000e-06 | 1.000 |

**notional**

| notional | n | max abs eps | mean eps | min eps | max eps | share eps<0 |
|---|---|---|---|---|---|---|
| -1e+08 | 48,330 | 1.499e-03 | -1.752e-04 | -1.499e-03 | -2.998e-06 | 1.000 |
| -1e+06 | 44,020 | 1.499e-03 | -1.899e-04 | -1.499e-03 | -8.000e-06 | 1.000 |
| -1e+04 | 16,709 | 1.499e-03 | -3.637e-04 | -1.499e-03 | -4.231e-05 | 1.000 |
| 1e+04 | 16,709 | 1.499e-03 | -3.637e-04 | -1.499e-03 | -4.231e-05 | 1.000 |
| 1e+06 | 44,020 | 1.499e-03 | -1.899e-04 | -1.499e-03 | -8.000e-06 | 1.000 |
| 1e+08 | 48,330 | 1.499e-03 | -1.752e-04 | -1.499e-03 | -2.998e-06 | 1.000 |

**NS level b0**

| NS level b0 | n | max abs eps | mean eps | min eps | max eps | share eps<0 |
|---|---|---|---|---|---|---|
| -0.010 | 44,148 | 1.499e-03 | -2.102e-04 | -1.499e-03 | -2.999e-06 | 1.000 |
| +0.000 | 44,030 | 1.499e-03 | -2.104e-04 | -1.499e-03 | -2.999e-06 | 1.000 |
| +0.020 | 43,632 | 1.499e-03 | -2.106e-04 | -1.499e-03 | -2.998e-06 | 1.000 |
| +0.040 | 43,308 | 1.499e-03 | -2.100e-04 | -1.499e-03 | -2.998e-06 | 1.000 |
| +0.080 | 43,000 | 1.499e-03 | -2.088e-04 | -1.499e-03 | -2.999e-06 | 1.000 |

**NS slope b1**

| NS slope b1 | n | max abs eps | mean eps | min eps | max eps | share eps<0 |
|---|---|---|---|---|---|---|
| -0.030 | 73,034 | 1.499e-03 | -2.096e-04 | -1.499e-03 | -2.999e-06 | 1.000 |
| +0.000 | 72,734 | 1.499e-03 | -2.100e-04 | -1.499e-03 | -2.998e-06 | 1.000 |
| +0.030 | 72,350 | 1.499e-03 | -2.104e-04 | -1.499e-03 | -2.999e-06 | 1.000 |

**NS curv b2**

| NS curv b2 | n | max abs eps | mean eps | min eps | max eps | share eps<0 |
|---|---|---|---|---|---|---|
| -0.030 | 72,872 | 1.499e-03 | -2.100e-04 | -1.499e-03 | -2.998e-06 | 1.000 |
| +0.000 | 72,712 | 1.499e-03 | -2.100e-04 | -1.499e-03 | -2.999e-06 | 1.000 |
| +0.030 | 72,534 | 1.499e-03 | -2.100e-04 | -1.499e-03 | -2.998e-06 | 1.000 |

## 5b. Dependence on each dimension -- spline (primary filter, n=342,118)

**node**

| node | n | max abs eps | mean eps | min eps | max eps | share eps<0 |
|---|---|---|---|---|---|---|
| 0.25y | 32,758 | 3.519e-03 | +6.851e-06 | -5.230e-04 | +3.519e-03 | 0.455 |
| 0.5y | 35,298 | 1.370e-02 | -3.873e-05 | -1.283e-02 | +1.370e-02 | 0.712 |
| 1y | 38,626 | 6.248e-02 | -1.851e-05 | -6.248e-02 | +4.968e-02 | 0.574 |
| 2y | 41,888 | 7.314e-02 | -1.086e-04 | -7.314e-02 | +4.244e-02 | 0.781 |
| 3y | 41,068 | 4.309e-02 | +2.049e-04 | -4.309e-02 | +2.779e-02 | 0.466 |
| 5y | 38,566 | 4.262e-01 | -2.672e-04 | -4.262e-01 | +3.138e-02 | 0.811 |
| 10y | 35,188 | 2.463e-01 | -1.230e-04 | -4.464e-03 | +2.463e-01 | 0.833 |
| 15y | 31,346 | 4.354e-01 | -6.168e-04 | -4.354e-01 | +2.128e-02 | 0.587 |
| 20y | 27,522 | 1.203e-03 | -3.956e-04 | -1.203e-03 | +7.046e-05 | 0.780 |
| 30y | 19,858 | 1.499e-03 | -3.006e-04 | -1.499e-03 | +2.526e-05 | 0.552 |

**maturity**

| maturity | n | max abs eps | mean eps | min eps | max eps | share eps<0 |
|---|---|---|---|---|---|---|
| 0.25 | 2,160 | 1.250e-05 | -1.250e-05 | -1.250e-05 | -1.250e-05 | 1.000 |
| 0.4 | 8,640 | 1.417e-05 | -4.990e-06 | -1.417e-05 | +8.846e-07 | 0.625 |
| 0.5 | 2,160 | 2.500e-05 | -2.500e-05 | -2.500e-05 | -2.500e-05 | 1.000 |
| 0.75 | 10,800 | 2.917e-05 | -7.394e-06 | -2.917e-05 | +1.024e-05 | 0.500 |
| 1 | 3,490 | 5.000e-05 | -4.484e-05 | -5.000e-05 | -2.500e-05 | 1.000 |
| 1.3 | 15,120 | 6.925e-05 | -1.410e-05 | -6.925e-05 | +3.217e-05 | 0.628 |
| 2 | 6,774 | 3.886e-04 | -4.435e-05 | -9.999e-05 | +3.886e-04 | 0.867 |
| 2.7 | 18,080 | 9.846e-05 | -2.355e-05 | -9.846e-05 | +6.497e-05 | 0.582 |
| 3 | 8,356 | 2.374e-04 | -1.049e-04 | -2.374e-04 | +4.760e-06 | 0.946 |
| 4 | 22,658 | 1.747e-04 | -2.634e-05 | -1.747e-04 | +1.130e-04 | 0.620 |
| 5 | 13,782 | 1.265e-03 | -1.571e-04 | -1.265e-03 | +9.915e-05 | 0.763 |
| 6.5 | 24,836 | 3.827e-04 | -3.924e-05 | -3.827e-04 | +3.105e-04 | 0.565 |
| 7 | 25,138 | 3.781e-04 | -4.246e-05 | -3.781e-04 | +3.257e-04 | 0.559 |
| 8.3 | 26,090 | 3.113e-04 | -4.976e-05 | -3.113e-04 | +2.966e-04 | 0.538 |
| 10 | 18,452 | 7.621e-04 | -6.234e-05 | -4.998e-04 | +7.621e-04 | 0.581 |
| 12 | 25,686 | 2.593e-02 | -8.286e-05 | -1.937e-02 | +2.593e-02 | 0.641 |
| 15 | 18,410 | 6.248e-02 | +7.692e-06 | -6.248e-02 | +3.190e-02 | 0.720 |
| 17.5 | 25,630 | 2.463e-01 | +4.039e-05 | -4.464e-03 | +2.463e-01 | 0.593 |
| 20 | 20,130 | 4.968e-02 | -2.236e-04 | -2.965e-02 | +4.968e-02 | 0.699 |
| 25 | 25,818 | 4.354e-01 | -5.900e-04 | -4.354e-01 | +4.244e-02 | 0.703 |
| 30 | 19,908 | 2.779e-02 | -9.395e-04 | -1.056e-02 | +2.779e-02 | 0.931 |

**coupon**

| coupon | n | max abs eps | mean eps | min eps | max eps | share eps<0 |
|---|---|---|---|---|---|---|
| 0.000 | 42,988 | 1.499e-03 | -1.082e-04 | -1.499e-03 | +5.273e-04 | 0.626 |
| 0.010 | 56,472 | 2.779e-02 | -1.145e-04 | -1.540e-02 | +2.779e-02 | 0.645 |
| 0.025 | 58,628 | 3.962e-02 | -9.522e-05 | -3.962e-02 | +3.190e-02 | 0.653 |
| 0.050 | 60,294 | 2.463e-01 | -4.760e-05 | -6.248e-02 | +2.463e-01 | 0.663 |
| 0.080 | 61,448 | 4.354e-01 | -3.199e-04 | -4.354e-01 | +4.968e-02 | 0.675 |
| 0.120 | 62,288 | 6.248e-02 | -1.539e-04 | -6.248e-02 | +4.968e-02 | 0.681 |

**freq**

| freq | n | max abs eps | mean eps | min eps | max eps | share eps<0 |
|---|---|---|---|---|---|---|
| 1 | 169,068 | 4.354e-01 | -1.746e-04 | -4.354e-01 | +3.974e-02 | 0.658 |
| 2 | 173,050 | 2.463e-01 | -1.115e-04 | -6.573e-02 | +2.463e-01 | 0.660 |

**notional**

| notional | n | max abs eps | mean eps | min eps | max eps | share eps<0 |
|---|---|---|---|---|---|---|
| -1e+08 | 81,231 | 4.354e-01 | -1.285e-04 | -4.354e-01 | +2.463e-01 | 0.619 |
| -1e+06 | 66,557 | 1.096e-01 | -1.095e-04 | -9.682e-02 | +1.096e-01 | 0.648 |
| -1e+04 | 23,271 | 9.703e-03 | -2.872e-04 | -9.703e-03 | +4.787e-03 | 0.832 |
| 1e+04 | 23,271 | 9.703e-03 | -2.872e-04 | -9.703e-03 | +4.787e-03 | 0.832 |
| 1e+06 | 66,557 | 1.096e-01 | -1.095e-04 | -9.682e-02 | +1.096e-01 | 0.648 |
| 1e+08 | 81,231 | 4.354e-01 | -1.285e-04 | -4.354e-01 | +2.463e-01 | 0.619 |

**NS level b0**

| NS level b0 | n | max abs eps | mean eps | min eps | max eps | share eps<0 |
|---|---|---|---|---|---|---|
| -0.010 | 70,164 | 4.262e-01 | -2.018e-04 | -4.262e-01 | +2.934e-02 | 0.648 |
| +0.000 | 69,598 | 2.463e-01 | -7.016e-05 | -2.505e-02 | +2.463e-01 | 0.653 |
| +0.020 | 68,452 | 7.314e-02 | -1.673e-04 | -7.314e-02 | +3.073e-02 | 0.661 |
| +0.040 | 67,702 | 6.248e-02 | -2.281e-05 | -6.248e-02 | +3.138e-02 | 0.661 |
| +0.080 | 66,202 | 4.354e-01 | -2.535e-04 | -4.354e-01 | +4.968e-02 | 0.673 |

**NS slope b1**

| NS slope b1 | n | max abs eps | mean eps | min eps | max eps | share eps<0 |
|---|---|---|---|---|---|---|
| -0.030 | 114,632 | 4.354e-01 | -1.552e-04 | -4.354e-01 | +1.745e-01 | 0.658 |
| +0.000 | 114,050 | 4.029e-01 | -1.376e-04 | -4.029e-01 | +2.043e-01 | 0.659 |
| +0.030 | 113,436 | 3.749e-01 | -1.352e-04 | -3.749e-01 | +2.463e-01 | 0.660 |

**NS curv b2**

| NS curv b2 | n | max abs eps | mean eps | min eps | max eps | share eps<0 |
|---|---|---|---|---|---|---|
| -0.030 | 114,496 | 4.354e-01 | -1.682e-04 | -4.354e-01 | +7.046e-02 | 0.657 |
| +0.000 | 114,062 | 4.006e-01 | -1.344e-04 | -4.006e-01 | +1.096e-01 | 0.659 |
| +0.030 | 113,560 | 3.712e-01 | -1.253e-04 | -3.712e-01 | +2.463e-01 | 0.661 |

## 6. Main-effect variance shares eta^2 = Var(E[eps|factor]) / Var(eps)

Computed on the primary-filtered sample. For 'spline' also on a robust subsample (|A_k| >= 1% of |parallel PV01|) to avoid domination by cancellation outliers.

| sample | node | maturity | coupon | freq | notional | NS level b0 | NS slope b1 | NS curv b2 |
|---|---|---|---|---|---|---|---|---|
| linear | 0.827 | 0.321 | 0.010 | 0.001 | 0.069 | 0.000 | 0.000 | 0.000 |
| spline | 0.004 | 0.005 | 0.001 | 0.000 | 0.000 | 0.001 | 0.000 | 0.000 |
| spline, robust | 0.122 | 0.217 | 0.002 | 0.000 | 0.010 | 0.000 | 0.000 | 0.000 |

## 6b. Ceteris-paribus variability

For each factor F: group observations that agree on every other dimension (interp, freq, maturity, coupon, notional, curve b0/b1/b2, node), compute range(eps) within the group as F alone moves. Sample: |A_k| >= 1% |par01| (notional-invariant filter). Reported as range relative to the group's mean |eps| (median / 95% / max over groups) and the share of groups where eps changes sign.

| interp | factor moved | groups | median range/mean|eps| | q95 | max | share sign change |
|---|---|---|---|---|---|---|
| linear | notional | 32,380 | 8.50e-09 | 5.57e-07 | 2.29e-05 | 0.000 |
| linear | coupon | 40,422 | 1.62e-07 | 1.06e-01 | 1.89e-01 | 0.000 |
| linear | freq | 95,256 | 7.29e-03 | 2.66e-01 | 5.19e-01 | 0.000 |
| linear | NS level b0 | 39,672 | 1.95e-03 | 1.25e-02 | 5.38e-02 | 0.000 |
| linear | NS slope b1 | 64,758 | 1.01e-04 | 1.17e-03 | 4.29e-03 | 0.000 |
| linear | NS curv b2 | 64,770 | 1.17e-04 | 1.19e-03 | 3.24e-03 | 0.000 |
| linear | maturity | 32,400 | 7.80e-01 | 1.31e+00 | 1.51e+00 | 0.000 |
| linear | node | 54,006 | 9.38e-01 | 1.95e+00 | 2.72e+00 | 0.000 |
| spline | notional | 53,015 | 1.82e-08 | 3.08e-06 | 2.03e-04 | 0.000 |
| spline | coupon | 57,432 | 3.17e-02 | 1.99e+00 | 5.27e+00 | 0.031 |
| spline | freq | 158,442 | 2.10e-03 | 1.35e-01 | 4.87e-01 | 0.000 |
| spline | NS level b0 | 64,608 | 3.39e-03 | 6.84e-01 | 3.59e+00 | 0.007 |
| spline | NS slope b1 | 106,050 | 7.52e-05 | 1.37e-02 | 8.53e-02 | 0.000 |
| spline | NS curv b2 | 106,008 | 1.50e-04 | 2.40e-02 | 2.07e-01 | 0.000 |
| spline | maturity | 32,400 | 2.93e+00 | 6.18e+00 | 9.07e+00 | 0.997 |
| spline | node | 54,270 | 3.58e+00 | 5.87e+00 | 5.98e+00 | 0.728 |

Notional row: range is pure roundoff (eps is homogeneous of degree 0 in N, incl. its sign). Any notional effect on max/threshold statistics is a selection effect of the absolute filter.

## 7. Max |eps| vs filter choice

| filter | n linear | max|eps| linear | n spline | max|eps| spline |
|---|---|---|---|---|
| abs >= 0 | 289,980 | 1.499e-03 | 540,000 | 4.746e-01 |
| abs >= 1e-06 | 289,980 | 1.499e-03 | 534,672 | 4.746e-01 |
| abs >= 0.001 | 289,738 | 1.499e-03 | 501,162 | 4.746e-01 |
| abs >= 0.1 | 256,888 | 1.499e-03 | 423,812 | 4.746e-01 |
| abs >= 1 | 218,118 | 1.499e-03 | 342,118 | 4.354e-01 |
| abs >= 10 | 165,074 | 1.499e-03 | 259,580 | 4.354e-01 |
| abs >= 100 | 121,458 | 1.499e-03 | 179,656 | 1.096e-01 |
| abs >= 1000 | 68,656 | 1.499e-03 | 106,980 | 2.128e-02 |
| rel >= 0 x |par01| | 289,980 | 1.499e-03 | 540,000 | 4.746e-01 |
| rel >= 1e-06 x |par01| | 289,980 | 1.499e-03 | 525,354 | 4.746e-01 |
| rel >= 0.0001 x |par01| | 289,506 | 1.499e-03 | 473,058 | 4.354e-01 |
| rel >= 0.001 x |par01| | 271,494 | 1.499e-03 | 421,428 | 6.573e-02 |
| rel >= 0.01 x |par01| | 194,280 | 1.499e-03 | 318,090 | 2.099e-02 |
| rel >= 0.05 x |par01| | 135,636 | 1.499e-03 | 224,988 | 3.742e-03 |
| rel >= 0.1 x |par01| | 118,236 | 1.499e-03 | 172,770 | 2.141e-03 |

## 8. Spline: anatomy of large relative errors

| |A_k| / |par01| | n | max |eps| | median |eps| | share eps>0 |
|---|---|---|---|---|
| [1e-06, 0.0001) | 4,776 | 4.262e-01 | 2.813e-07 | 0.348 |
| [0.0001, 0.001) | 20,538 | 4.354e-01 | 1.137e-05 | 0.565 |
| [0.001, 0.01) | 58,202 | 6.573e-02 | 3.150e-05 | 0.432 |
| [0.01, 0.1) | 102,072 | 2.099e-02 | 4.081e-05 | 0.482 |
| [0.1, 1) | 137,964 | 2.141e-03 | 1.953e-04 | 0.210 |
| [1, inf) | 18,566 | 1.499e-03 | 9.999e-05 | 0.000 |

| kappa | n | max |eps| | median |eps| | median |A_k|/|par01| |
|---|---|---|---|---|
| 1 (no cancellation) | 95,132 | 1.499e-03 | 2.618e-05 | 1.51e-01 |
| (1, 1.5) | 169,062 | 1.479e-03 | 9.808e-05 | 1.66e-01 |
| [1.5, 3) | 34,974 | 1.576e-03 | 1.393e-04 | 2.45e-02 |
| [3, 10) | 29,836 | 4.787e-03 | 2.182e-04 | 4.68e-03 |
| [10, 100) | 12,040 | 2.128e-02 | 1.562e-03 | 1.75e-03 |
| [100, 1000) | 1,050 | 4.354e-01 | 9.263e-03 | 9.71e-05 |
| [1000, inf) | 24 | 4.262e-01 | 4.968e-02 | 1.93e-05 |

Share of long-bond node deltas with 'wrong' (positive) sign under spline, primary filter: 0.340

_Runtime: engine 0.24s, analysis+IO 4.80s._
