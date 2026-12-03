# adtest: Python port vs MATLAB R2025b

960 cases: 911 match, 49 documented divergences, 0 failures.

Tolerance for deterministic and seeded Monte-Carlo cases: relative difference <= 1e-09 (absolute differences <= 1e-12 count as equal). Warnings and errors must match MATLAB's identifiers in order.

| group | cases | match | divergence | fail | with warnings | max abs diff stat | max abs diff p | max abs diff CV |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| composite:ev | 28 | 28 | 0 | 0 | 12 | 1.1e-13 | 5.7e-14 | 2.2e-16 |
| composite:exponential | 56 | 56 | 0 | 0 | 28 | 2.3e-13 | 2.3e-14 | 4.4e-16 |
| composite:extreme value | 56 | 56 | 0 | 0 | 29 | 2.3e-13 | 2.1e-14 | 2.2e-16 |
| composite:lognormal | 56 | 56 | 0 | 0 | 15 | 1.1e-13 | 1.4e-13 | 2.2e-16 |
| composite:normal | 92 | 92 | 0 | 0 | 30 | 2.3e-13 | 6.8e-14 | 2.2e-16 |
| composite:weibull | 56 | 56 | 0 | 0 | 16 | 2.3e-13 | 6.5e-13 | 2.2e-16 |
| edge | 46 | 42 | 4 | 0 | 14 | 4.5e-13 | 1.7e-14 | 1.3e-13 |
| mc:ev | 6 | 6 | 0 | 0 | 0 | 3.6e-15 | 0.0e+00 | 5.4e-15 |
| mc:exponential | 6 | 6 | 0 | 0 | 0 | 1.1e-14 | 0.0e+00 | 6.9e-15 |
| mc:lognormal | 6 | 6 | 0 | 0 | 0 | 1.4e-14 | MC (statistical) | MC (statistical) |
| mc:normal | 6 | 6 | 0 | 0 | 0 | 7.1e-15 | MC (statistical) | MC (statistical) |
| mc:simple | 9 | 9 | 0 | 0 | 0 | 3.6e-15 | 0.0e+00 | 4.0e-15 |
| mc:weibull | 6 | 6 | 0 | 0 | 0 | 3.6e-15 | 0.0e+00 | 1.4e-14 |
| simple:asymptotic | 137 | 122 | 15 | 0 | 86 | 9.1e-13 | 7.0e-13 | 3.0e-13 |
| simple:finite | 394 | 364 | 30 | 0 | 52 | 9.1e-13 | 2.1e-13 | 8.9e-16 |

## Monte-Carlo, normal family (independent random streams)

| case | mctol | detail |
|---|---:|---|
| mc-norm-n6-tol0.01-a0.05 | 0.01 | |dp|=0.0055, |dcv|=0.0025 |
| mc-norm-n6-tol0.02-a0.0001 | 0.02 | |dp|=0.0070, |dcv|=0.0522 |
| mc-norm-n25-tol0.01-a0.05 | 0.01 | |dp|=0.0100, |dcv|=0.0118 |
| mc-norm-n25-tol0.02-a0.0001 | 0.02 | |dp|=0.0180, |dcv|=0.1060 |
| mc-norm-n80-tol0.01-a0.05 | 0.01 | |dp|=0.0000, |dcv|=0.0238 |
| mc-norm-n80-tol0.02-a0.0001 | 0.02 | |dp|=0.0000, |dcv|=0.0262 |
| mc-logn-n6-tol0.01-a0.05 | 0.01 | |dp|=0.0221, |dcv|=0.0067 |
| mc-logn-n6-tol0.02-a0.0001 | 0.02 | |dp|=0.0020, |dcv|=0.1505 |
| mc-logn-n25-tol0.01-a0.05 | 0.01 | |dp|=0.0110, |dcv|=0.0136 |
| mc-logn-n25-tol0.02-a0.0001 | 0.02 | |dp|=0.0060, |dcv|=0.3014 |
| mc-logn-n80-tol0.01-a0.05 | 0.01 | |dp|=0.0000, |dcv|=0.0545 |
| mc-logn-n80-tol0.02-a0.0001 | 0.02 | |dp|=0.0080, |dcv|=0.5280 |

## Documented divergences

| case | detail |
|---|---|
| simple-Normal(0.0, 1.0)-5-0 | MATLAB errors for CV (BadAlpha2); Python CV=NaN + warning |
| simple-Normal(0.0, 1.0)-48-0-asym | MATLAB errors for CV (BadAlpha2); Python CV=NaN + warning |
| simple-Normal(0.0, 1.0)-1000-0 | MATLAB errors for CV (BadAlpha2); Python CV=NaN + warning |
| simple-Normal(1.5, 0.3)-4-0 | MATLAB errors for CV (BadAlpha2); Python CV=NaN + warning |
| simple-Normal(1.5, 0.3)-5-0 | MATLAB errors for CV (BadAlpha2); Python CV=NaN + warning |
| simple-Normal(1.5, 0.3)-7-0 | MATLAB errors for CV (BadAlpha2); Python CV=NaN + warning |
| simple-Normal(1.5, 0.3)-30-0 | MATLAB errors for CV (BadAlpha2); Python CV=NaN + warning |
| simple-Exponential(2.0,)-32-0 | MATLAB errors for CV (BadAlpha2); Python CV=NaN + warning |
| simple-Exponential(2.0,)-121-0-asym | MATLAB errors for CV (BadAlpha2); Python CV=NaN + warning |
| simple-Exponential(2.0,)-1000-0 | MATLAB errors for CV (BadAlpha2); Python CV=NaN + warning |
| simple-Uniform(-1.0, 3.0)-2-0 | MATLAB errors for CV (BadAlpha2); Python CV=NaN + warning |
| simple-Uniform(-1.0, 3.0)-4-0 | MATLAB errors for CV (BadAlpha2); Python CV=NaN + warning |
| simple-Uniform(-1.0, 3.0)-10-0-asym | MATLAB errors for CV (BadAlpha2); Python CV=NaN + warning |
| simple-Weibull(1.5, 2.5)-1000-0 | MATLAB errors for CV (BadAlpha2); Python CV=NaN + warning |
| simple-ExtremeValue(0.5, 2.0)-3-0-asym | MATLAB errors for CV (BadAlpha2); Python CV=NaN + warning |
| simple-ExtremeValue(0.5, 2.0)-30-0-asym | MATLAB errors for CV (BadAlpha2); Python CV=NaN + warning |
| simple-ExtremeValue(0.5, 2.0)-100-0 | MATLAB errors for CV (BadAlpha2); Python CV=NaN + warning |
| simple-Lognormal(0.2, 0.7)-48-0-asym | MATLAB errors for CV (BadAlpha2); Python CV=NaN + warning |
| simple-Lognormal(0.2, 0.7)-1000-0-asym | MATLAB errors for CV (BadAlpha2); Python CV=NaN + warning |
| simple-Gamma(2.0, 1.5)-40-0-asym | MATLAB errors for CV (BadAlpha2); Python CV=NaN + warning |
| simple-Logistic(0.0, 1.0)-20-0 | MATLAB errors for CV (BadAlpha2); Python CV=NaN + warning |
| simple-Normal(0.0, 1.0)-1-1 | MATLAB errors for CV (BadAlpha2); Python CV=NaN + warning |
| simple-Normal(0.0, 1.0)-30-1 | MATLAB errors for CV (BadAlpha2); Python CV=NaN + warning |
| simple-Normal(0.0, 1.0)-300-1-asym | MATLAB fzero fails for CV; Python CV=0.20149221641658 (1-ADInf(CV)-alpha=0.0e+00) |
| simple-Normal(1.5, 0.3)-10-1 | MATLAB errors for CV (BadAlpha2); Python CV=NaN + warning |
| simple-Normal(1.5, 0.3)-16-1 | MATLAB errors for CV (BadAlpha2); Python CV=NaN + warning |
| simple-Normal(1.5, 0.3)-20-1 | MATLAB errors for CV (BadAlpha2); Python CV=NaN + warning |
| simple-Normal(1.5, 0.3)-40-1 | MATLAB errors for CV (BadAlpha2); Python CV=NaN + warning |
| simple-Normal(1.5, 0.3)-300-1 | MATLAB errors for CV (BadAlpha2); Python CV=NaN + warning |
| simple-Exponential(2.0,)-7-1 | MATLAB errors for CV (BadAlpha2); Python CV=NaN + warning |
| simple-Exponential(2.0,)-40-1 | MATLAB errors for CV (BadAlpha2); Python CV=NaN + warning |
| simple-Uniform(-1.0, 3.0)-3-1 | MATLAB errors for CV (BadAlpha2); Python CV=NaN + warning |
| simple-Uniform(-1.0, 3.0)-64-1-asym | MATLAB errors for CV (BadAlpha2); Python CV=NaN + warning |
| simple-Uniform(-1.0, 3.0)-100-1-asym | MATLAB errors for CV (BadAlpha2); Python CV=NaN + warning |
| simple-Weibull(1.5, 2.5)-16-1 | MATLAB errors for CV (BadAlpha2); Python CV=NaN + warning |
| simple-Weibull(1.5, 2.5)-32-1 | MATLAB errors for CV (BadAlpha2); Python CV=NaN + warning |
| simple-Weibull(1.5, 2.5)-64-1 | MATLAB errors for CV (BadAlpha2); Python CV=NaN + warning |
| simple-ExtremeValue(0.5, 2.0)-7-1-asym | MATLAB errors for CV (BadAlpha2); Python CV=NaN + warning |
| simple-Lognormal(0.2, 0.7)-20-1-asym | MATLAB errors for CV (BadAlpha2); Python CV=NaN + warning |
| simple-Gamma(2.0, 1.5)-7-1-asym | MATLAB errors for CV (BadAlpha2); Python CV=NaN + warning |
| simple-Gamma(2.0, 1.5)-32-1 | MATLAB errors for CV (BadAlpha2); Python CV=NaN + warning |
| simple-Gamma(2.0, 1.5)-121-1 | MATLAB errors for CV (BadAlpha2); Python CV=NaN + warning |
| simple-Logistic(0.0, 1.0)-1-1 | MATLAB errors for CV (BadAlpha2); Python CV=NaN + warning |
| simple-Logistic(0.0, 1.0)-7-1 | MATLAB errors for CV (BadAlpha2); Python CV=NaN + warning |
| simple-asym-node-a0.99 | MATLAB fzero fails for CV; Python CV=0.20149221641658 (1-ADInf(CV)-alpha=0.0e+00) |
| edge-asym-a0.99 | MATLAB fzero fails for CV; Python CV=0.20149221641658 (1-ADInf(CV)-alpha=0.0e+00) |
| edge-simple-a-low | MATLAB errors for CV (BadAlpha2); Python CV=NaN + warning |
| edge-simple-a-high | MATLAB errors for CV (BadAlpha2); Python CV=NaN + warning |
| edge-asym-a-low | MATLAB errors for CV (BadAlpha2); Python CV=NaN + warning |

## Failures

None.

Run time: MATLAB batch 5.5 s (including start-up), Python 1.5 s.
