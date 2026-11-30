# Frequency Estimation of a Complex Exponential

## Context

Graded lab ("BE noté") for the Estimation course (F-SI301, Signal & Systems track) at ISAE-SUPAERO, September 2022.
Done by Santo Mancuso with Vincenzo Cavalieri.
Original French title: *Estimation de la fréquence d'une exponentielle complexe*.

## Objective

The goal is to estimate the angular frequency $\omega_0$ of a noisy complex exponential:

$$x(n) = A\,e^{i(n\omega_0+\theta)} + b(n),\qquad b(n)\sim\mathcal{CN}(0,\sigma^2),\quad n=0,\dots,N-1 .$$

The exact maximum-likelihood (ML) estimator maximises the periodogram, which is expensive to compute. The lab derives simpler estimators based on the signal phase and compares their mean squared error (MSE) with the ML estimator and with the Cramér-Rao bound (CRB), as a function of the signal-to-noise ratio $\mathrm{SNR} = A^2/\sigma^2$ and of the number of samples $N$.

## Method

**ML estimator:**

$$\hat\omega_0^{\mathrm{ML}} = \arg\max_\omega \frac{1}{N}\Big|\sum_n x(n)e^{-in\omega}\Big|^2 .$$

In the script it is computed with a zero-padded FFT of $128N$ points.

**Phase model at high SNR (derived by hand in the report):**

- At high SNR, $x(n) \simeq A e^{i(n\omega_0+\theta+u(n))}$ with $u(n)\sim\mathcal N(0,\sigma^2/2A^2)$.
- The phase differences $\Delta\phi(n) = \phi[x^*(n)x(n+1)] \simeq \omega_0 + v(n)$ give a linear model.
- Its noise $v(n)$ is coloured, with a tridiagonal covariance $\mathbf C = \frac{\sigma^2}{2A^2}\,\mathrm{tridiag}(-1,2,-1)$.

**Estimators compared:**

| Estimator | Expression | Note |
|---|---|---|
| $\hat\omega_0^{(1)}$ | $\sum_{n=0}^{N-2} w(n)\,\Delta\phi(n)$, with $w(n)=\frac{6(n+1)(N-n-1)}{N(N^2-1)}$ | ML on $\Delta\phi$ (coloured noise) |
| $\hat\omega_0^{(2)}$ | $\frac{1}{N-1}\sum_{n=0}^{N-2} \Delta\phi(n)$ | assumes white noise |
| $\hat\omega_0^{(3)}$ | $\phi\big[\sum_n w(n)\,x^*(n)x(n+1)\big]$ | phase and sum swapped |
| $\hat\omega_0^{(4)}$ | $\phi\big[\frac{1}{N-1}\sum_n x^*(n)x(n+1)\big]$ | phase and sum swapped |

**Variances derived in the report:**

$$\mathrm{var}(\hat\omega_0^{(1)}) = \frac{6\sigma^2}{A^2N(N^2-1)} = \mathrm{CRB},\qquad
\mathrm{var}(\hat\omega_0^{(2)}) = \frac{\sigma^2}{A^2(N-1)^2} = \frac{N(N+1)}{6(N-1)}\,\mathrm{var}(\hat\omega_0^{(1)}) .$$

**Simulation:** with $\omega_0 = 0.2$ rad/sample and $\theta = \pi/4$, the script estimates the empirical MSE of the five estimators by Monte Carlo (K = 1000 draws per point) and produces two figures:

1. **MSE vs SNR**, one subplot per $N \in \{10, 30, 100\}$, for J = 50 SNR values between -10 dB and +10 dB (the report figure used N = 30 and 200 SNR values).
2. **MSE vs N** at a fixed SNR of 10 dB, for $N \in \{5, 10, 20, 30, 50, 100, 200\}$.

Both figures show the CRB (solid black) and the theoretical variance of $\hat\omega_0^{(2)}$, $\frac{N(N+1)}{6(N-1)}\,\mathrm{CRB}$ (dashed black). The Monte-Carlo loop is in a local function `eqm_estimateurs` at the end of the script.

## Folder structure

```
complex-exponential-frequency-estimation/
├── src/estimation_frequence_exponentielle.m   Monte-Carlo simulation (French comments)
└── report/report_Mancuso_Cavalieri.pdf        handout with handwritten derivations (in French)
```

## How to run

- MATLAB R2021b or later (R2016b minimum, for local functions in scripts)
- No toolbox is required (only core functions such as `fft`, `angle` and `randn`)

Run `src/estimation_frequence_exponentielle.m`. All parameters are at the top of the script:

- `listeN`: values of $N$ for the MSE vs SNR figure (default `[10 30 100]`; `N = 30` is the case shown in the report);
- `J`, `K`: number of SNR values and of Monte-Carlo draws per point;
- `facteurFFT`: zero-padding factor of the ML FFT (128, so the FFT has $128N$ points);
- `RSBfixe_dB`, `listeNfixe`: fixed SNR and values of $N$ for the MSE vs N figure.

The run time is dominated by the ML estimator (one FFT of $128N$ points per draw) and is a few minutes with the default values. Reduce `K`, `J` or the lists of $N$ for a faster run. The local function at the end of the script requires MATLAB R2016b or later.

## Key results (from the report)

- **Linear model on the phase differences:** at high SNR the phase-difference model is linear in $\omega_0$. The ML estimator on $\Delta\phi$ has a variance equal to the CRB, so it is **efficient at high SNR**.
- **Cost of assuming white noise:** the simple average $\hat\omega_0^{(2)}$ ignores the noise colouring. Its variance is larger by a factor $N(N+1)/(6(N-1))$.
- **Simulation with N = 30:** the periodogram-maximum ML estimator performs best of all estimators. Above an SNR threshold of about -1 dB it follows the CRB.
- **Phase-based estimators:** they are cheaper to compute but approach the CRB more slowly as the SNR increases.
- **Effect of N (extension of the script):** the MSE vs N figure and the dashed theoretical curve show the gap between $\hat\omega_0^{(2)}$ and the CRB, which grows like $N/6$ for large $N$. The numbers on these extra figures are not in the report and should be read from a MATLAB run.

## Scope

Covered:

- Monte-Carlo comparison of the periodogram ML estimator and the four phase-based estimators (equations (10) to (13) of the handout) with the CRB, as a function of the SNR and of $N$.
- Overlay of the theoretical variances derived in the report: CRB (= variance of $\hat\omega_0^{(1)}$ at high SNR) and variance of $\hat\omega_0^{(2)}$.

Not covered:

- The theoretical derivations (high-SNR phase model, covariance of the phase-difference noise, ML on $\Delta\phi$, variances) are handwritten in the report and are not reproduced in code.
- No refinement of the ML estimate beyond the zero-padded FFT grid (no interpolation or Newton step), and no study of the SNR threshold below which the estimators break down beyond what the figures show.

## Report

[report/report_Mancuso_Cavalieri.pdf](report/report_Mancuso_Cavalieri.pdf) is written in **French**. It is a scan of the course handout with the students' handwritten derivations, followed by the simulation results.
