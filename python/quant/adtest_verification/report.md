# adtest: Python implementation vs MATLAB R2025b (reference)

960 cases: 909 match, 51 expected differences, 0 failures.

Deterministic cases: relative difference <= 1e-09, or <= 0.0001 when an extreme value / Weibull fit is involved (absolute differences <= 1e-12 count as equal). Monte-Carlo cases: p-values within 5 combined standard errors, critical values within 5 standard errors of a simulated quantile. Warnings and errors must match MATLAB's, in order.

| group | cases | match | expected diff | fail | with warnings | max abs diff stat | max abs diff p | max abs diff CV |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| composite:ev | 84 | 84 | 0 | 0 | 41 | 2.1e-05 | 5.7e-06 | 2.2e-16 |
| composite:exponential | 56 | 56 | 0 | 0 | 28 | 2.3e-13 | 2.3e-14 | 4.4e-16 |
| composite:lognormal | 56 | 56 | 0 | 0 | 15 | 1.1e-13 | 1.4e-13 | 2.2e-16 |
| composite:normal | 92 | 92 | 0 | 0 | 30 | 3.4e-13 | 1.2e-13 | 2.2e-16 |
| composite:weibull | 56 | 56 | 0 | 0 | 16 | 7.7e-05 | 1.3e-05 | 2.2e-16 |
| edge | 46 | 40 | 6 | 0 | 12 | 1.5e-05 | 1.7e-14 | 2.8e-13 |
| mc:ev | 6 | 6 | 0 | 0 | 0 | 3.4e-06 | MC (statistical) | MC (statistical) |
| mc:exponential | 6 | 6 | 0 | 0 | 0 | 1.1e-14 | MC (statistical) | MC (statistical) |
| mc:lognormal | 6 | 6 | 0 | 0 | 0 | 1.4e-14 | MC (statistical) | MC (statistical) |
| mc:normal | 6 | 6 | 0 | 0 | 0 | 7.1e-15 | MC (statistical) | MC (statistical) |
| mc:simple | 9 | 9 | 0 | 0 | 0 | 1.4e-14 | MC (statistical) | MC (statistical) |
| mc:weibull | 6 | 6 | 0 | 0 | 0 | 5.6e-06 | MC (statistical) | MC (statistical) |
| simple:asymptotic | 137 | 122 | 15 | 0 | 86 | 9.1e-13 | 7.0e-13 | 4.5e-13 |
| simple:finite | 394 | 364 | 30 | 0 | 52 | 9.1e-13 | 1.4e-13 | 8.9e-16 |

## Monte-Carlo (independent random streams)

| case | mctol | detail |
|---|---:|---|
| mc-simple-n5-tol0.01 | 0.01 | |dp|=0.0070 (5 se 0.071), |dcv|=0.1621 (5 se 0.804) |
| mc-simple-n5-tol0.02 | 0.02 | |dp|=0.0040 (5 se 0.141), |dcv|=0.0842 (5 se 0.527) |
| mc-simple-n5-tol0.005 | 0.005 | |dp|=0.0018 (5 se 0.035), |dcv|=0.1938 (5 se 1.968) |
| mc-simple-n20-tol0.01 | 0.01 | |dp|=0.0119 (5 se 0.071), |dcv|=0.1313 (5 se 0.804) |
| mc-simple-n20-tol0.02 | 0.02 | |dp|=0.0190 (5 se 0.141), |dcv|=0.0870 (5 se 0.527) |
| mc-simple-n20-tol0.005 | 0.005 | |dp|=0.0112 (5 se 0.035), |dcv|=0.0661 (5 se 1.968) |
| mc-simple-n100-tol0.01 | 0.01 | |dp|=0.0095 (5 se 0.071), |dcv|=0.1966 (5 se 0.804) |
| mc-simple-n100-tol0.02 | 0.02 | |dp|=0.0210 (5 se 0.141), |dcv|=0.2429 (5 se 0.527) |
| mc-simple-n100-tol0.005 | 0.005 | |dp|=0.0047 (5 se 0.035), |dcv|=0.0339 (5 se 1.968) |
| mc-exp-n6-tol0.01-a0.05 | 0.01 | |dp|=0.0115 (5 se 0.071), |dcv|=0.0227 (5 se 0.373) |
| mc-exp-n6-tol0.02-a0.0001 | 0.02 | |dp|=0.0080 (5 se 0.141), |dcv|=0.8636 (5 se 10.010) |
| mc-exp-n25-tol0.01-a0.05 | 0.01 | |dp|=0.0010 (5 se 0.071), |dcv|=0.0503 (5 se 0.373) |
| mc-exp-n25-tol0.02-a0.0001 | 0.02 | |dp|=0.0080 (5 se 0.141), |dcv|=1.0019 (5 se 10.010) |
| mc-exp-n80-tol0.01-a0.05 | 0.01 | |dp|=0.0000 (5 se 0.071), |dcv|=0.1237 (5 se 0.373) |
| mc-exp-n80-tol0.02-a0.0001 | 0.02 | |dp|=0.0000 (5 se 0.141), |dcv|=1.7125 (5 se 10.010) |
| mc-ev-n6-tol0.01-a0.05 | 0.01 | |dp|=0.0000 (5 se 0.071), |dcv|=0.0187 (5 se 0.179) |
| mc-ev-n6-tol0.02-a0.0001 | 0.02 | |dp|=0.0160 (5 se 0.141), |dcv|=0.1298 (5 se 4.483) |
| mc-ev-n25-tol0.01-a0.05 | 0.01 | |dp|=0.0045 (5 se 0.071), |dcv|=0.0049 (5 se 0.179) |
| mc-ev-n25-tol0.02-a0.0001 | 0.02 | |dp|=0.0140 (5 se 0.141), |dcv|=0.1359 (5 se 4.483) |
| mc-ev-n80-tol0.01-a0.05 | 0.01 | |dp|=0.0093 (5 se 0.071), |dcv|=0.0002 (5 se 0.179) |
| mc-ev-n80-tol0.02-a0.0001 | 0.02 | |dp|=0.0180 (5 se 0.141), |dcv|=0.0494 (5 se 4.483) |
| mc-weibull-n6-tol0.01-a0.05 | 0.01 | |dp|=0.0307 (5 se 0.071), |dcv|=0.0242 (5 se 0.179) |
| mc-weibull-n6-tol0.02-a0.0001 | 0.02 | |dp|=0.0480 (5 se 0.141), |dcv|=0.5155 (5 se 4.483) |
| mc-weibull-n25-tol0.01-a0.05 | 0.01 | |dp|=0.0163 (5 se 0.071), |dcv|=0.0086 (5 se 0.179) |
| mc-weibull-n25-tol0.02-a0.0001 | 0.02 | |dp|=0.0030 (5 se 0.141), |dcv|=0.0652 (5 se 4.483) |
| mc-weibull-n80-tol0.01-a0.05 | 0.01 | |dp|=0.0009 (5 se 0.071), |dcv|=0.0159 (5 se 0.179) |
| mc-weibull-n80-tol0.02-a0.0001 | 0.02 | |dp|=0.0060 (5 se 0.141), |dcv|=0.1151 (5 se 4.483) |
| mc-norm-n6-tol0.01-a0.05 | 0.01 | |dp|=0.0288 (5 se 0.071), |dcv|=0.0019 (5 se 0.170) |
| mc-norm-n6-tol0.02-a0.0001 | 0.02 | |dp|=0.0200 (5 se 0.141), |dcv|=0.0661 (5 se 4.071) |
| mc-norm-n25-tol0.01-a0.05 | 0.01 | |dp|=0.0014 (5 se 0.071), |dcv|=0.0069 (5 se 0.170) |
| mc-norm-n25-tol0.02-a0.0001 | 0.02 | |dp|=0.0130 (5 se 0.141), |dcv|=0.0101 (5 se 4.071) |
| mc-norm-n80-tol0.01-a0.05 | 0.01 | |dp|=0.0000 (5 se 0.071), |dcv|=0.0156 (5 se 0.170) |
| mc-norm-n80-tol0.02-a0.0001 | 0.02 | |dp|=0.0000 (5 se 0.141), |dcv|=0.1647 (5 se 4.071) |
| mc-logn-n6-tol0.01-a0.05 | 0.01 | |dp|=0.0124 (5 se 0.071), |dcv|=0.0399 (5 se 0.170) |
| mc-logn-n6-tol0.02-a0.0001 | 0.02 | |dp|=0.0230 (5 se 0.141), |dcv|=0.0918 (5 se 4.071) |
| mc-logn-n25-tol0.01-a0.05 | 0.01 | |dp|=0.0000 (5 se 0.071), |dcv|=0.0197 (5 se 0.170) |
| mc-logn-n25-tol0.02-a0.0001 | 0.02 | |dp|=0.0020 (5 se 0.141), |dcv|=0.1952 (5 se 4.071) |
| mc-logn-n80-tol0.01-a0.05 | 0.01 | |dp|=0.0000 (5 se 0.071), |dcv|=0.0005 (5 se 0.170) |
| mc-logn-n80-tol0.02-a0.0001 | 0.02 | |dp|=0.0030 (5 se 0.141), |dcv|=0.3569 (5 se 4.071) |

## Expected differences

| case | detail |
|---|---|
| simple-Normal(0.0, 1.0)-5-0 | finite-sample CV outside table: MATLAB errors, Python NaN + warning |
| simple-Normal(0.0, 1.0)-48-0-asym | asymptotic CV: MATLAB errors (BadAlpha2); Python CV=0.143651656188, 1-ADInf(CV)-alpha=0.0e+00 |
| simple-Normal(0.0, 1.0)-1000-0 | finite-sample CV outside table: MATLAB errors, Python NaN + warning |
| simple-Normal(1.5, 0.3)-4-0 | finite-sample CV outside table: MATLAB errors, Python NaN + warning |
| simple-Normal(1.5, 0.3)-5-0 | finite-sample CV outside table: MATLAB errors, Python NaN + warning |
| simple-Normal(1.5, 0.3)-7-0 | finite-sample CV outside table: MATLAB errors, Python NaN + warning |
| simple-Normal(1.5, 0.3)-30-0 | finite-sample CV outside table: MATLAB errors, Python NaN + warning |
| simple-Exponential(2.0,)-32-0 | finite-sample CV outside table: MATLAB errors, Python NaN + warning |
| simple-Exponential(2.0,)-121-0-asym | asymptotic CV: MATLAB errors (BadAlpha2); Python CV=0.143651656188, 1-ADInf(CV)-alpha=0.0e+00 |
| simple-Exponential(2.0,)-1000-0 | finite-sample CV outside table: MATLAB errors, Python NaN + warning |
| simple-Uniform(-1.0, 3.0)-2-0 | finite-sample CV outside table: MATLAB errors, Python NaN + warning |
| simple-Uniform(-1.0, 3.0)-4-0 | finite-sample CV outside table: MATLAB errors, Python NaN + warning |
| simple-Uniform(-1.0, 3.0)-10-0-asym | asymptotic CV: MATLAB errors (BadAlpha2); Python CV=0.1795464695, 1-ADInf(CV)-alpha=3.1e-14 |
| simple-Weibull(1.5, 2.5)-1000-0 | finite-sample CV outside table: MATLAB errors, Python NaN + warning |
| simple-ExtremeValue(0.5, 2.0)-3-0-asym | asymptotic CV: MATLAB errors (BadAlpha2); Python CV=8.12202181097, 1-ADInf(CV)-alpha=-1.1e-17 |
| simple-ExtremeValue(0.5, 2.0)-30-0-asym | asymptotic CV: MATLAB errors (BadAlpha2); Python CV=7.08962112768, 1-ADInf(CV)-alpha=-3.3e-17 |
| simple-ExtremeValue(0.5, 2.0)-100-0 | finite-sample CV outside table: MATLAB errors, Python NaN + warning |
| simple-Lognormal(0.2, 0.7)-48-0-asym | asymptotic CV: MATLAB errors (BadAlpha2); Python CV=0.1795464695, 1-ADInf(CV)-alpha=3.1e-14 |
| simple-Lognormal(0.2, 0.7)-1000-0-asym | asymptotic CV: MATLAB errors (BadAlpha2); Python CV=7.08962112768, 1-ADInf(CV)-alpha=-3.3e-17 |
| simple-Gamma(2.0, 1.5)-40-0-asym | asymptotic CV: MATLAB errors (BadAlpha2); Python CV=0.143651656188, 1-ADInf(CV)-alpha=0.0e+00 |
| simple-Logistic(0.0, 1.0)-20-0 | finite-sample CV outside table: MATLAB errors, Python NaN + warning |
| simple-Normal(0.0, 1.0)-1-1 | finite-sample CV outside table: MATLAB errors, Python NaN + warning |
| simple-Normal(0.0, 1.0)-30-1 | finite-sample CV outside table: MATLAB errors, Python NaN + warning |
| simple-Normal(0.0, 1.0)-300-1-asym | asymptotic CV: MATLAB errors (LengthArg2); Python CV=0.201492216417, 1-ADInf(CV)-alpha=4.0e-15 |
| simple-Normal(1.5, 0.3)-10-1 | finite-sample CV outside table: MATLAB errors, Python NaN + warning |
| simple-Normal(1.5, 0.3)-16-1 | finite-sample CV outside table: MATLAB errors, Python NaN + warning |
| simple-Normal(1.5, 0.3)-20-1 | finite-sample CV outside table: MATLAB errors, Python NaN + warning |
| simple-Normal(1.5, 0.3)-40-1 | finite-sample CV outside table: MATLAB errors, Python NaN + warning |
| simple-Normal(1.5, 0.3)-300-1 | finite-sample CV outside table: MATLAB errors, Python NaN + warning |
| simple-Exponential(2.0,)-7-1 | finite-sample CV outside table: MATLAB errors, Python NaN + warning |
| simple-Exponential(2.0,)-40-1 | finite-sample CV outside table: MATLAB errors, Python NaN + warning |
| simple-Uniform(-1.0, 3.0)-3-1 | finite-sample CV outside table: MATLAB errors, Python NaN + warning |
| simple-Uniform(-1.0, 3.0)-64-1-asym | asymptotic CV: MATLAB errors (BadAlpha2); Python CV=0.143651656188, 1-ADInf(CV)-alpha=0.0e+00 |
| simple-Uniform(-1.0, 3.0)-100-1-asym | asymptotic CV: MATLAB errors (BadAlpha2); Python CV=0.1795464695, 1-ADInf(CV)-alpha=3.1e-14 |
| simple-Weibull(1.5, 2.5)-16-1 | finite-sample CV outside table: MATLAB errors, Python NaN + warning |
| simple-Weibull(1.5, 2.5)-32-1 | finite-sample CV outside table: MATLAB errors, Python NaN + warning |
| simple-Weibull(1.5, 2.5)-64-1 | finite-sample CV outside table: MATLAB errors, Python NaN + warning |
| simple-ExtremeValue(0.5, 2.0)-7-1-asym | asymptotic CV: MATLAB errors (BadAlpha2); Python CV=8.12202181097, 1-ADInf(CV)-alpha=-1.1e-17 |
| simple-Lognormal(0.2, 0.7)-20-1-asym | asymptotic CV: MATLAB errors (BadAlpha2); Python CV=0.143651656188, 1-ADInf(CV)-alpha=0.0e+00 |
| simple-Gamma(2.0, 1.5)-7-1-asym | asymptotic CV: MATLAB errors (BadAlpha2); Python CV=0.143651656188, 1-ADInf(CV)-alpha=0.0e+00 |
| simple-Gamma(2.0, 1.5)-32-1 | finite-sample CV outside table: MATLAB errors, Python NaN + warning |
| simple-Gamma(2.0, 1.5)-121-1 | finite-sample CV outside table: MATLAB errors, Python NaN + warning |
| simple-Logistic(0.0, 1.0)-1-1 | finite-sample CV outside table: MATLAB errors, Python NaN + warning |
| simple-Logistic(0.0, 1.0)-7-1 | finite-sample CV outside table: MATLAB errors, Python NaN + warning |
| simple-asym-node-a0.99 | asymptotic CV: MATLAB errors (LengthArg2); Python CV=0.201492216417, 1-ADInf(CV)-alpha=4.0e-15 |
| edge-all-nan-simple | empty sample: MATLAB returns NaN, Python raises |
| edge-norm-constant | degenerate data: MATLAB stat=Inf, p=0.0005; Python stat=NaN, p=0; both reject |
| edge-asym-a0.99 | asymptotic CV: MATLAB errors (LengthArg2); Python CV=0.201492216417, 1-ADInf(CV)-alpha=4.0e-15 |
| edge-simple-a-low | finite-sample CV outside table: MATLAB errors, Python NaN + warning |
| edge-simple-a-high | finite-sample CV outside table: MATLAB errors, Python NaN + warning |
| edge-asym-a-low | asymptotic CV: MATLAB errors (BadAlpha2); Python CV=8.12202181097, 1-ADInf(CV)-alpha=-1.1e-17 |

## Failures

None.

Run time: MATLAB batch 10.1 s (including start-up), Python 1.0 s.
