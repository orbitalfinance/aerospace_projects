# Flutter Mode Identification by Spectral Methods

## Context

Graded lab ("BE2") for the Modelling course (Modélisation) at ISAE-SUPAERO, October 2022.
Done by Santo Mancuso with Vincenzo Cavalieri.
Original French title: *Identification paramétrique des modes de flottement par une méthode spectrale*.

## Objective

The goal is to identify the frequency response of an aeroelastic aircraft model (a reference state-space model with 5 flutter modes, sampled at 128 Hz) from simulated input/output measurements. The analysis band is 1-4 Hz. The method is the Welch averaged-periodogram method. Before that, the lab looks at the statistical properties of the periodogram on simple test signals.

## Method

**1. Periodogram analysis** ($\Delta t = 0.1$ s, $n_t = 512$ samples)

- Gaussian pseudo-white noise with $\sigma^2 = 2$. Its autocorrelation is estimated with `xcorr` using the biased estimator $\hat R_u(k) = \frac{1}{n_t}\sum_n u(n)\,u(n+k)$. The value at zero lag, $\hat R_u(0)$, is printed next to the theoretical variance 2.
- The periodogram of a 2.4 Hz sinusoid, without noise and then with noise:

$$\hat\Phi(f) = \frac{\Delta t}{n_t}\,\big|\mathrm{FFT}(u)\big|^2 .$$

  The signal power $\int \hat\Phi(f)\,df$ is checked against $A^2/2$.
- 500 Monte-Carlo runs estimate the mean and standard deviation of the periodogram for $n_t = 512$ and $n_t = 64$. Both cases are computed in the same run (one figure per $n_t$). This shows that the periodogram is not a consistent estimator.

**2. Transfer-function identification** ($\Delta t = 1/128$ s, 128 s of data)

- The continuous model `sysref5` is discretised with `c2d` and driven by white noise with unit spectral density.
- The measured output variance is compared with the theoretical value from the discrete Lyapunov equation:

$$A P A^\top - P + B Q B^\top = 0,\qquad \sigma_y^2 = C P C^\top + D Q D^\top,\qquad Q = 1/\Delta t .$$

- The reference gain and phase come from `freqresp` on the discrete model.
- The Welch estimate of the transfer function uses segments of $N$ points, a Hanning or rectangular window $w$, and an overlap of $R$ points. The input auto-spectrum and the input/output cross-spectrum are averaged over the segments:

$$\hat H(f) = \frac{\hat\Phi_{uy}(f)}{\hat\Phi_{uu}(f)},\qquad
\hat\Phi_{uy} = \sum_{\text{segments}} \frac{\Delta t}{N\,\overline{w^2}}\,U_w^*(f)\,Y_w(f).$$

  The estimate is repeated over 100 random draws, with and without measurement noise (S/N = 5). The parametric study covers the simple periodogram baseline (a single rectangular window of $N = n_t$ points, no overlap), $N \in \{2048, 4096, 8192\}$, $R \in \{0, 50\%, 80\%\}$ and the window type.
- The study cases are listed at the top of the script in a cell array `casEtude` of `{N, window, overlap}` entries. By default only the best case of the report runs ($N = 8192$, $R = 80\%$, Hanning), so a single run stays quick. Setting `executerTousLesCas = true` runs every case and produces one figure per case.
- Window naming: the report text calls the tapered window "Hamming", but the code and the figures of the report use the **Hanning** window (`hanning`). The code keeps Hanning.

## Folder structure

```
flutter-mode-identification/
├── src/identification_modes_flottement.m   main script (French comments)
├── data/DataBE2.mat                        reference state-space model sysref5
├── lib/                                    helper functions provided by the course
└── report/report_Mancuso_Cavalieri.pdf     lab report (in French)
```

## How to run

- MATLAB R2021b or later
- Signal Processing Toolbox (`xcorr`, `hanning`)
- Control System Toolbox (`c2d`, `lsim`, `dlyap`, `freqresp`)

Open MATLAB and run `src/identification_modes_flottement.m`. The paths are resolved relative to the script, so it works from any current folder. The Welch study parameters are set at the top of the script:

- `casEtude`: list of `{N, window, overlap}` cases (`N = []` means the simple periodogram, $N = n_t$);
- `casDefaut`: index of the case run by default (the best case, $N = 8192$, $R = 80\%$, Hanning);
- `executerTousLesCas`: `true` to run every case (one figure per case, longer run), `false` for the default case only;
- `avecBruitMesure`: measurement noise on or off (S/N = 5);
- `nTirages`: number of random draws per case (100).

The results are random (`randn`), so the numbers change slightly from run to run. `sgtitle` requires MATLAB R2018b or later.

## Key results (from the report)

- **Autocorrelation:** the white-noise autocorrelation is about equal to the variance (2) at zero lag and negligible elsewhere.
- **Sinusoid power:** the periodogram of the sinusoid peaks at ±2.4 Hz. Integrating it with `trapz` gives the theoretical power $A^2/2 = 0.5$.
- **Periodogram consistency:** at the sinusoid frequency, the variance of the periodogram does not decrease when the number of samples increases, so the estimator is **not consistent**.
- **Output variance:** the measured output variance of the reference model is $\sigma_y^2 \approx 436.85$ (one run). The Lyapunov value is $442.94$.
- **Welch, effect of the window:** without measurement noise and with $N = 2048$, the Hanning window performs much better than the rectangular window.
- **Welch, effect of N and R:** a larger $N$ gives better frequency resolution, but fewer segments and therefore a higher variance. Overlap increases the number of segments and reduces the variance. Without measurement noise, the best trade-off was $N = 8192$, $R = 80\%$ with a Hanning window.
- **Effect of measurement noise:** adding measurement noise (S/N = 5) has the same N and R trends, with small differences near 4 Hz. It degrades the estimator only slightly.

## Scope

Covered:

- Part 1 in full: white-noise autocorrelation (with the zero-lag variance check), periodogram of a clean and a noisy sinusoid, signal power, and the 500-run statistics for $n_t = 512$ and $n_t = 64$.
- Part 2 in full: response to white noise and Lyapunov variance check, reference gain and phase, the Welch estimator of the transfer function over 100 draws, the parametric study (simple periodogram, window, $N$, overlap) and the effect of measurement noise.

Not covered:

- Parametric identification of the modes (fitting frequencies and damping ratios to the estimated transfer function): the lab stops at the non-parametric estimate.
- Only one measurement channel is used, as required by the handout; no multi-channel or coherence analysis.
- The comments and conclusions on the figures are in the report, not printed by the script.

## Report

[report/report_Mancuso_Cavalieri.pdf](report/report_Mancuso_Cavalieri.pdf) is written in **French**.

## Files provided by the course

The two functions in `lib/` were provided by the course: `defplot` (subplot helper) and `tlabel` (legend helper).
