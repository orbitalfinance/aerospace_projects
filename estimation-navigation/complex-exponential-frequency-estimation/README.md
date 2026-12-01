# Frequency Estimation of a Complex Exponential

## Context

Graded lab ("BE noté") for the Estimation course (F-SI301, Signal & Systems track) at ISAE-SUPAERO, September 2022.
Done by Santo Mancuso with Vincenzo Cavalieri.
Original French title: *Estimation de la fréquence d'une exponentielle complexe*.

## Objective

The goal is to estimate the angular frequency $\omega_0$ of a noisy complex exponential:

$$x(n) = A\,e^{i(n\omega_0+\theta)} + b(n),\qquad b(n)\sim\mathcal{CN}(0,\sigma^2),\quad n=0,\dots,N-1 ,$$

with $A$ and $\theta$ unknown. The exact maximum-likelihood (ML) estimator maximises the periodogram,

$$\hat\omega_0^{\mathrm{ML}} = \arg\max_\omega \frac{1}{N}\Big|\sum_{n=0}^{N-1} x(n)e^{-in\omega}\Big|^2 ,$$

which is expensive to compute. The lab derives simpler estimators based on the phase of the signal at high signal-to-noise ratio $\mathrm{SNR} = A^2/\sigma^2$, and compares their mean squared error (MSE) with the ML estimator and with the Cramér-Rao bound (CRB), as a function of the SNR and of $N$.

## Theory (questions 1 to 6 of the handout)

**1. Phase model at high SNR.** Write $x(n) = A e^{i(n\omega_0+\theta)}\big(1 + \tilde b(n)/A\big)$ with $\tilde b(n) = b(n)e^{-i(n\omega_0+\theta)} = \tilde b_r(n) + i\,\tilde b_i(n)$. Since $b(n) = b_r(n) + i\,b_i(n)$ with $b_r, b_i$ independent $\mathcal N(0,\sigma^2/2)$,

$$\tilde b_i(n) = b_i(n)\cos(n\omega_0+\theta) - b_r(n)\sin(n\omega_0+\theta).$$

When $A^2 \gg \sigma^2$, the real part $\tilde b_r/A$ only changes the amplitude, and $1 + i\,\delta \simeq e^{i\delta}$ for $\delta \ll 1$, so

$$x(n) \simeq A\,e^{i(n\omega_0+\theta+u(n))},\qquad u(n) = \frac{\tilde b_i(n)}{A}.$$

$u(n)$ is a linear combination of Gaussian variables, so it is Gaussian, with $\mathbb E[u(n)] = 0$ and $\mathbb E[u(n)^2] = \frac{1}{A^2}\big(\frac{\sigma^2}{2}\cos^2 + \frac{\sigma^2}{2}\sin^2\big) = \frac{\sigma^2}{2A^2}$ (using $\mathbb E[b_r b_i] = 0$). The samples are independent, so $u(n)$ is white: $u(n)\sim\mathcal N(0, \sigma^2/2A^2)$ and $\phi[x(n)] \simeq n\omega_0 + \theta + u(n)$.

**2. Coloured noise of the phase differences.** To avoid phase unwrapping, the lab uses the phase differences

$$\Delta\phi(n) = \phi[x^*(n)x(n+1)] \simeq \omega_0 + v(n),\qquad v(n) = u(n+1) - u(n),\quad n = 0,\dots,N-2 .$$

$\mathbb E[v(n)] = 0$ and, since $\mathbb E[u(k)u(l)] = \frac{\sigma^2}{2A^2}\delta(k-l)$,

$$r_{vv}(m) = \mathbb E[v(n)v(n+m)] = \frac{\sigma^2}{2A^2}\big[2\delta(m) - \delta(m-1) - \delta(m+1)\big],$$

so $v(n)$ is coloured (correlated with its neighbours) and its covariance matrix is tridiagonal:

$$\mathbf C = \mathbb E[\mathbf v\mathbf v^\top] = \frac{\sigma^2}{2A^2}\,\mathrm{tridiag}(-1,\,2,\,-1)\quad\text{(size } N-1).$$

**3. ML estimator on the phase differences.** The model $\boldsymbol{\Delta\phi} = \mathbf 1\,\omega_0 + \mathbf v$ is linear with Gaussian noise, so the ML estimator is the weighted least-squares solution

$$\hat\omega_0^{(1)} = (\mathbf 1^\top\mathbf C^{-1}\mathbf 1)^{-1}\,\mathbf 1^\top\mathbf C^{-1}\boldsymbol{\Delta\phi}.$$

With the given inverse $\mathbf C^{-1}(k,l) = \frac{2A^2}{\sigma^2}\big[\min(k,l) - \frac{kl}{N}\big]$, the sum of column $l$ is $\frac{A^2}{\sigma^2}\,l(N-l)$, and the sum of all the elements is $\mathbf 1^\top\mathbf C^{-1}\mathbf 1 = \frac{A^2}{\sigma^2}\sum_{l=1}^{N-1} l(N-l) = \frac{A^2}{\sigma^2}\,\frac{N(N^2-1)}{6}$. Hence (with $n = l-1$)

$$\hat\omega_0^{(1)} = \sum_{n=0}^{N-2} w(n)\,\Delta\phi(n),\qquad w(n) = \frac{6\,(n+1)(N-n-1)}{N(N^2-1)} .$$

The weights are largest in the middle of the record and sum to 1.

**4. Variance of $\hat\omega_0^{(1)}$ and CRB.** For a linear Gaussian model, $\mathrm{var}(\hat\omega_0^{(1)}) = (\mathbf 1^\top\mathbf C^{-1}\mathbf 1)^{-1}$:

$$\mathrm{var}(\hat\omega_0^{(1)}) = \frac{6\,\sigma^2}{A^2N(N^2-1)} = \mathrm{CRB}(\omega_0).$$

This is exactly the CRB of the frequency of a complex exponential in white Gaussian noise (with unknown amplitude and phase), so $\hat\omega_0^{(1)}$ is efficient at high SNR.

**5. Simplified estimator assuming white noise.** If $v(n)$ is assumed white, $\mathbf C \propto \mathbf I$ and the ML estimator becomes the plain average

$$\hat\omega_0^{(2)} = \frac{1}{N-1}\sum_{n=0}^{N-2}\phi[x^*(n)x(n+1)] .$$

Its true variance uses the true (coloured) covariance: $\mathrm{var}(\hat\omega_0^{(2)}) = \frac{1}{(N-1)^2}\,\mathbf 1^\top\mathbf C\,\mathbf 1$. The sum of all the elements of $\mathrm{tridiag}(-1,2,-1)$ is 2 (the sum telescopes: $\sum v(n) = u(N-1) - u(0)$), so

$$\mathrm{var}(\hat\omega_0^{(2)}) = \frac{\sigma^2}{A^2(N-1)^2} = \frac{N(N+1)}{6(N-1)}\,\mathrm{var}(\hat\omega_0^{(1)}) .$$

The ratio is 1 for $N = 2$ and grows like $N/6$: ignoring the colour of the noise costs a factor 17 (12.3 dB) for $N = 100$. In fact $\hat\omega_0^{(2)}$ only uses the first and last phases, $(\phi(N-1) - \phi(0))/(N-1)$, and throws away the information of the samples in between.

**6. Phase and sum swapped.** To simplify further, the phase is taken after the (weighted) sum of the products instead of before:

$$\hat\omega_0^{(3)} = \phi\Big[\sum_{n=0}^{N-2} w(n)\,x^*(n)x(n+1)\Big],\qquad \hat\omega_0^{(4)} = \phi\Big[\frac{1}{N-1}\sum_{n=0}^{N-2} x^*(n)x(n+1)\Big].$$

Only one phase is computed, so there is no wrapping of the individual phase differences. $\hat\omega_0^{(4)}$ is the phase of the lag-1 sample autocorrelation of $x$.

## Simulation

With $\omega_0 = 0.2$ rad/sample, $\theta = \pi/4$ and $\sigma^2 = 1$, the script estimates the MSE of the five estimators by Monte Carlo with K = 2000 draws per point:

1. **MSE vs SNR** for $N \in \{10, 30, 100\}$, 81 SNR values from -10 dB to +10 dB (step 0.25 dB);
2. **MSE vs N** at a fixed SNR of 10 dB, for $N \in \{5, 10, 20, 30, 50, 100, 200\}$.

The ML estimator is the maximum of a zero-padded FFT of $128N$ points. Both figures show the CRB (solid black) and the theoretical variance of $\hat\omega_0^{(2)}$ (dashed black). The script prints the MSE tables, the threshold SNR of the ML estimator and of $\hat\omega_0^{(1)}$, and the ratios between the simulated MSE and the theory at 10 dB. All the numbers below are printed by the script (seed 1).

### MSE vs SNR

![MSE vs SNR for N = 10, 30 and 100](figures/eqm_vs_rsb.png)

*Figure 1: MSE (dB) of the five estimators vs SNR for N = 10, 30 and 100, with the CRB and the theoretical variance of $\hat\omega_0^{(2)}$.*

MSE in dB (rad²), N = 30:

| SNR (dB) | ML | $\hat\omega^{(1)}$ | $\hat\omega^{(2)}$ | $\hat\omega^{(3)}$ | $\hat\omega^{(4)}$ | CRB | var($\hat\omega^{(2)}$) theory |
|---|---|---|---|---|---|---|---|
| -10 | 2.84 | -8.52 | -8.90 | 2.78 | 2.59 | -26.53 | -19.25 |
| -5 | -6.12 | -10.62 | -11.01 | -3.22 | -3.73 | -31.53 | -24.25 |
| 0 | -36.24 | -15.88 | -16.31 | -15.84 | -16.51 | -36.53 | -29.25 |
| 5 | -41.48 | -29.27 | -28.41 | -26.55 | -26.58 | -41.53 | -34.25 |
| 10 | -46.63 | -46.47 | -38.93 | -36.47 | -35.16 | -46.53 | -39.25 |

Threshold SNR (lowest SNR above which the MSE stays within 3 dB of the CRB) and ratios at 10 dB:

| N | ML threshold | $\hat\omega^{(1)}$ threshold | ML / CRB | $\hat\omega^{(1)}$ / CRB | $\hat\omega^{(2)}$ / var theory | $\hat\omega^{(3)}$ / CRB | $\hat\omega^{(4)}$ / CRB |
|---|---|---|---|---|---|---|---|
| 10 | 3.25 dB | 6.25 dB | 1.06 | 1.09 | 1.09 | 2.26 | 3.12 |
| 30 | -1.00 dB | 8.50 dB | 0.98 | 1.01 | 1.08 | 10.14 | 13.71 |
| 100 | -5.50 dB | 9.00 dB | 1.03 | 1.05 | 1.05 | 104.31 | 101.39 |

- **ML estimator:** it has the lowest MSE of all the estimators above its threshold and follows the CRB (ratio 0.98 to 1.06 at 10 dB). Below the threshold, the periodogram maximum sometimes falls on a noise peak anywhere in $(-\pi, \pi]$ (outliers), and the MSE rises by up to about 40 dB within 5 dB of SNR (from -47.04 dB at -5 dB to -4.48 dB at -10 dB for N = 100). The threshold decreases with $N$ (3.25, -1.00 and -5.50 dB) because the periodogram peak grows with the signal energy $N A^2$: in terms of $N\cdot\mathrm{SNR}$, the threshold is between 13.25 and 14.5 dB for the three values of $N$. In the threshold region the MSE depends on a few outliers among the 2000 draws, which explains the jagged ML curves.
- **$\hat\omega_0^{(1)}$ (ML on the phase differences):** it reaches the CRB at high SNR (ratio 1.01 to 1.09 at 10 dB), as predicted in question 4. Its threshold is much higher than the ML one (6.25 to 9.00 dB) and increases with $N$: the linear phase model only holds when no phase difference wraps around $\pm\pi$, and the more differences there are, the more likely one of them wraps.
- **$\hat\omega_0^{(2)}$ (white-noise assumption):** at high SNR it follows its theoretical variance (ratio 1.05 to 1.09 at 10 dB), which is above the CRB by $N(N+1)/6(N-1)$.
- **$\hat\omega_0^{(3)}$ and $\hat\omega_0^{(4)}$ (phase of the sum):** they are the cheapest, but at 10 dB their MSE is 2 to 3 times the CRB for $N = 10$ and about 100 times for $N = 100$. Each product $x^*(n)x(n+1)$ contains the noise-times-noise term $b^*(n)b(n+1)$, which is white and is not cancelled by the differencing; its contribution decreases only as $1/\mathrm{SNR}^2$ and $1/N$. The MSE curves of $\hat\omega_0^{(3)}$ and $\hat\omega_0^{(4)}$ indeed fall by about 20 dB per 10 dB of SNR for $N = 100$ (from -21.79 to -42.03 dB for $\hat\omega_0^{(3)}$ between 0 and 10 dB), and reach the CRB only at a much higher SNR.
- **Very low SNR:** all the estimators are far above the CRB. The phase-difference estimators $\hat\omega_0^{(1)}$ and $\hat\omega_0^{(2)}$ have a lower MSE than the ML there only because an average of nearly uniform wrapped phases stays close to 0, which is close to $\omega_0 = 0.2$; the ML outliers are spread over the whole interval.

### MSE vs N at 10 dB

![MSE vs N at SNR = 10 dB](figures/eqm_vs_n.png)

*Figure 2: MSE (dB) of the five estimators vs N at SNR = 10 dB, with the CRB and the theoretical variance of $\hat\omega_0^{(2)}$.*

| N | ML | $\hat\omega^{(1)}$ | $\hat\omega^{(2)}$ | $\hat\omega^{(3)}$ | $\hat\omega^{(4)}$ | CRB | var($\hat\omega^{(2)}$) theory | var($\hat\omega^{(2)}$) / CRB |
|---|---|---|---|---|---|---|---|---|
| 5 | -23.04 | -22.97 | -21.91 | -22.06 | -21.11 | -23.01 | -22.04 | 1.25 |
| 10 | -32.14 | -31.98 | -28.88 | -29.13 | -27.39 | -32.17 | -29.08 | 2.04 |
| 20 | -41.12 | -40.94 | -35.51 | -34.34 | -32.91 | -41.24 | -35.58 | 3.68 |
| 30 | -46.54 | -46.39 | -38.87 | -36.61 | -35.29 | -46.53 | -39.25 | 5.34 |
| 50 | -53.24 | -53.09 | -43.67 | -39.27 | -38.63 | -53.19 | -43.80 | 8.67 |
| 100 | -62.02 | -61.85 | -49.74 | -42.02 | -41.93 | -62.22 | -49.91 | 17.00 |
| 200 | -71.00 | -71.06 | -55.44 | -45.28 | -45.57 | -71.25 | -55.98 | 33.67 |

- The ML estimator and $\hat\omega_0^{(1)}$ stay on the CRB for every $N$ (within 0.4 dB), which falls by 30 dB per decade of $N$ (variance in $1/N^3$).
- $\hat\omega_0^{(2)}$ follows its theoretical variance within 0.6 dB and falls by only 20 dB per decade ($1/N^2$): the gap to the CRB is the factor $N(N+1)/6(N-1)$, from 1.25 for $N = 5$ to 33.67 for $N = 200$.
- $\hat\omega_0^{(3)}$ and $\hat\omega_0^{(4)}$ fall by only about 11 dB per decade (from -34.34 to -45.28 dB for $\hat\omega_0^{(3)}$ between $N = 20$ and $N = 200$), as expected from the $1/N$ noise-times-noise term. For $N \geq 20$ they are worse than the simple average $\hat\omega_0^{(2)}$.
- For small $N$ (5) all the estimators are within 2 dB of the CRB, since the factor $N(N+1)/6(N-1)$ is close to 1.

**Conclusion:** the ML estimator (periodogram maximum) is the best one and has the lowest threshold, at the cost of an FFT. $\hat\omega_0^{(1)}$ is an efficient, much cheaper alternative, but only above a higher SNR threshold. Ignoring the colour of the phase noise ($\hat\omega_0^{(2)}$) or averaging the products instead of the phases ($\hat\omega_0^{(3)}$, $\hat\omega_0^{(4)}$) simplifies the computation further but costs a loss that grows with $N$.

## Folder structure

```
complex-exponential-frequency-estimation/
├── src/estimation_frequence_exponentielle.m   Monte-Carlo simulation (French comments)
└── figures/                                   figures shown in this README
```

## How to run

- MATLAB R2021b or later (tested with R2026b).
- No toolbox is required (only core functions such as `fft`, `angle` and `randn`).

Run `src/estimation_frequence_exponentielle.m`. All parameters are at the top of the script:

- `graine`: seed of the random generator (default 1, reproducible results);
- `listeN`: values of $N$ for the MSE vs SNR figure (default `[10 30 100]`);
- `J`, `K`: number of SNR values (81) and of Monte-Carlo draws per point (2000);
- `facteurFFT`: zero-padding factor of the ML FFT (128, so the FFT has $128N$ points);
- `RSBfixe_dB`, `listeNfixe`: fixed SNR and values of $N$ for the MSE vs N figure;
- `seuilMV_dB`: margin above the CRB used to define the threshold SNR (3 dB);
- `SAVE_FIGURES`: `true` saves the two figures as PNG (110 dpi) in `figures/` (default `false`).

The run takes about 85 s of computation (about 105 s including the figures) with the default values. The cost is dominated by the ML estimator (one FFT of $128N$ points per draw). The Monte-Carlo draws are processed by blocks of columns, so each SNR value needs only a few FFT calls.

## Code changes

- The ML frequency grid is mapped to $(-\pi, \pi]$, like the phase-based estimators; before, an outlier near $2\pi$ was counted as an error of almost $2\pi$ instead of a small negative one.
- Fixed random seed, finer SNR grid (0.25 dB) and more draws (2000 instead of 1000), vectorised Monte-Carlo loop.
- Printed MSE tables, threshold SNR of the ML estimator and of $\hat\omega_0^{(1)}$, ratios to the theory.
- Figures: one legend shared by the three subplots, MSE axis labelled in dB (rad²), optional PNG export.

## Scope

Covered:

- The six theoretical questions of the handout (high-SNR phase model, coloured phase-difference noise, ML on the phase differences and its variance, white-noise simplification, phase-sum swap), written above.
- Monte-Carlo comparison of the periodogram ML estimator and of the four phase-based estimators with the CRB and with the theoretical variance of $\hat\omega_0^{(2)}$, as a function of the SNR (N = 10, 30, 100) and of $N$ (10 dB).

Not covered:

- No refinement of the ML estimate beyond the zero-padded FFT grid (no interpolation or Newton step). The grid step $2\pi/128N$ keeps its quantisation error below the CRB in the simulated range, as the ML MSE curves show.
- No analytical expression of the variance of $\hat\omega_0^{(3)}$ and $\hat\omega_0^{(4)}$, and no theory of the threshold SNR (only measured by simulation).
