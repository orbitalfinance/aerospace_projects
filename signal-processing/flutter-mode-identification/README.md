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

  The estimate is repeated over 100 random draws, without and with measurement noise (S/N = 5). The parametric study covers the simple periodogram baseline (a single rectangular window of $N = n_t$ points, no overlap), $N \in \{2048, 4096, 8192\}$, $R \in \{0, 50\%, 80\%\}$ and the window type.
- Quality indicators, computed in the 1-4 Hz band against the reference $H$ at the estimated frequencies and averaged over frequency: **bias** $= |\overline{\hat H} - H|/|H|$ (error of the mean estimate), **standard deviation** $= \mathrm{std}(\hat H)/|H|$ (spread of the 100 draws) and **RMS error** $= \sqrt{\overline{|\hat H - H|^2}}/|H|$.
- The study cases are listed at the top of the script in a cell array `casEtude` of `{N, window, overlap}` entries. By default only the best noise-free case ($N = 8192$, $R = 80\%$, Hanning) runs, without and then with measurement noise, so a single run stays quick. Setting `executerTousLesCas = true` runs every case and adds a summary figure of the bias and standard deviation of all cases.
- The phase is only defined modulo 360°. Each estimated phase is plotted with the determination closest to the reference phase. A draw-by-draw `unwrap` creates spurious 360° jumps near the anti-resonance at 1.55 Hz, where the gain is almost zero.

## Folder structure

```
flutter-mode-identification/
├── src/identification_modes_flottement.m   main script (French comments)
├── data/DataBE2.mat                        reference state-space model sysref5
├── lib/                                    helper functions provided by the course
└── figures/                                key figures (PNG) used in this README
```

## How to run

- MATLAB R2021b or later
- Signal Processing Toolbox (`xcorr`, `hanning`)
- Control System Toolbox (`c2d`, `lsim`, `dlyap`, `freqresp`, `damp`)

Open MATLAB and run `src/identification_modes_flottement.m`. The paths are resolved relative to the script, so it works from any current folder. The settings are at the top of the script:

- `casEtude`: list of `{N, window, overlap}` cases (`N = []` means the simple periodogram, $N = n_t$);
- `casDefaut`: index of the case run by default (case 8: $N = 8192$, $R = 80\%$, Hanning);
- `executerTousLesCas`: `true` to run all 8 cases (one figure per case plus a summary figure), `false` for the default case only;
- `listeBruitMesure`: measurement noise settings to run, `[false true]` by default (without noise for question 2.4, with S/N = 5 for question 2.5);
- `nTirages`: number of random draws per case (100);
- `sauverFigures`: `true` to export the key figures to `figures/`.

The random generator is seeded (`rng(1)`), so the results are reproducible. The default run takes about 1 minute in batch mode and produces 12 figures; the run with `executerTousLesCas = true` takes about 4 minutes and produces 27 figures.

## Results

All numbers below are copied from the console output of the script. The Welch table comes from the run with `executerTousLesCas = true`. The default run draws a different random sequence for the noisy case, so it prints slightly different values for case 8 with noise (bias 2.1 %, standard deviation 16.7 %, RMS error 17.0 %).

### 1.1 Autocorrelation of a white noise

![Autocorrelation of the white noise](figures/autocorrelation_bruit.png)

*Figure 1: biased autocorrelation estimate of 512 samples of a Gaussian white noise of variance 2 ($\Delta t = 0.1$ s).*

The autocorrelation is a peak at $\tau = 0$ and is close to zero elsewhere, as expected for a white noise. The value at zero lag is the estimated variance: $\hat R_u(0) = $ **2.0412**, against the theoretical value 2. At non-zero lags the largest value is $|\hat R_u| = 0.2622$; the estimation standard deviation there is about $\sigma^2/\sqrt{n_t} = 0.0884$, so this is a 3-sigma fluctuation over about 1000 lags, consistent with a white noise.

### 1.2 Periodogram of a sinusoid

![Periodogram of the sinusoid](figures/periodogramme_sinus.png)

*Figure 2: periodogram of a unit-amplitude sinusoid at 2.4 Hz (512 samples).*

The periodogram shows two lines at **±2.402 Hz** (the nearest bin to 2.4 Hz; the resolution is $1/(n_t\Delta t) = 0.0195$ Hz). Integrating it over frequency gives the signal power **0.4996**, against $A^2/2 = 0.5$.

### 1.3 Statistics of the periodogram (500 runs)

![Periodogram statistics, nt = 512](figures/stat_periodogramme_nt512.png)

*Figure 3: mean and standard deviation of the periodogram of the noisy sinusoid over 500 noise realisations, $n_t = 512$. Dashed line: theoretical noise level $\sigma^2\Delta t = 0.2$.*

![Periodogram statistics, nt = 64](figures/stat_periodogramme_nt64.png)

*Figure 4: same analysis with $n_t = 64$ samples.*

| $n_t$ | Noise bins: mean | Noise bins: std | Line bin | Line: mean | Line: std |
|---|---|---|---|---|---|
| 512 | 0.201 | 0.201 | 2.402 Hz | 12.328 | 2.244 |
| 64 | 0.204 | 0.206 | 2.344 Hz | 1.177 | 0.675 |

The noise statistics are averaged over the bins with $|f| < 2$ Hz. Theory for a white noise: mean $= \sigma^2\Delta t = 0.2$ and standard deviation $= $ mean $= 0.2$.

Comments:

- **The periodogram is unbiased for the white noise but not consistent.** On the noise bins the mean matches $\sigma^2\Delta t$, and the standard deviation is equal to the mean, whatever $n_t$ (0.201 for 512 samples, 0.206 for 64). Using 8 times more samples does not reduce the variance: the periodogram is not a consistent estimator. The standard deviation is higher at $f = 0$, where the FFT bin is real-valued (one degree of freedom instead of two).
- **More samples improve the resolution and the line contrast.** The line height is proportional to $n_t$ (about $A^2 n_t\Delta t/4$, i.e. 12.8 for 512 and 1.6 for 64, reduced by the leakage because 2.4 Hz is not exactly on a bin). With 64 samples the bin spacing is 0.156 Hz, so the line is wide and lands at 2.344 Hz, and the line-to-noise ratio is only about 6 instead of about 60.
- At the line, the standard deviation (2.244 and 0.675) comes from the cross term between the sinusoid and the noise. It also grows with $n_t$, so the relative fluctuation does not vanish either.

### 2.1 Response of the reference model to a white noise

![Response of the reference model](figures/reponse_modele_reference.png)

*Figure 5: output of the discretised reference model driven by a unit-spectral-density white noise (128 s at 128 Hz).*

| Output variance | Value |
|---|---|
| Measured on the simulation | 460.52 |
| Theory (discrete Lyapunov equation) | 442.94 |
| Relative difference | 4.0 % |

The measured variance agrees with the Lyapunov value within 4 %. The difference is the estimation error of a single 128 s record: the modes are lightly damped (damping ratios of 1 to 3 %), so the output is strongly correlated over several seconds, and the record contains far fewer independent samples than its 16385 points.

### 2.2 Gain and phase of the reference model

![Reference transfer function](figures/fonction_transfert_reference.png)

*Figure 6: gain and unwrapped phase of the discrete reference model in the 1-4 Hz band.*

The script prints the modes of `sysref5` (with `damp`):

| Mode | Frequency (Hz) | Damping ratio |
|---|---|---|
| 1 | 1.144 | 0.0339 |
| 2 | 1.736 | 0.0169 |
| 3 | 2.328 | 0.0290 |
| 4 | 2.920 | 0.0111 |
| 5 | 3.183 | 0.0313 |

Each mode gives a resonance peak in the gain and a phase drop of about 180°. The phase is unwrapped, so it decreases continuously down to about -700° at 4 Hz. There is an anti-resonance (gain close to zero, phase rise) near 1.55 Hz. The modes at 2.920 and 3.183 Hz are close, and the 2.920 Hz mode is the least damped one (the sharpest peak), so these two modes set the frequency resolution needed.

### 2.3 Welch estimator

The Welch estimator (auto-spectrum of the input, cross-spectrum input/output, $\hat H = \hat\Phi_{uy}/\hat\Phi_{uu}$) is implemented in the script. Each Welch figure overlays the 100 estimates (cyan), their mean (blue), the reference model (red, dashed) and the number of windows used.

### 2.4 Tuning without measurement noise

| Case | N | Window | Overlap | Windows | $\Delta f$ (Hz) | Bias | Std | RMS error |
|---|---|---|---|---|---|---|---|---|
| 1 | 16385 ($n_t$) | rect. | 0 % | 1 | 0.0078 | 5.1 % | 53.7 % | 54.0 % |
| 2 | 2048 | rect. | 0 % | 8 | 0.0625 | 9.9 % | 29.7 % | 32.5 % |
| 3 | 2048 | Hanning | 0 % | 8 | 0.0625 | 10.8 % | 13.3 % | 17.7 % |
| 4 | 2048 | Hanning | 50 % | 15 | 0.0625 | 11.1 % | 9.1 % | 14.8 % |
| 5 | 2048 | Hanning | 80 % | 35 | 0.0625 | 11.2 % | 6.8 % | 13.5 % |
| 6 | 4096 | Hanning | 50 % | 7 | 0.0312 | 3.5 % | 6.5 % | 7.5 % |
| 7 | 8192 | Hanning | 50 % | 3 | 0.0156 | 1.1 % | 5.6 % | 5.8 % |
| 8 | 8192 | Hanning | 80 % | 6 | 0.0156 | 1.1 % | 4.1 % | 4.3 % |

![Summary of the Welch study](figures/synthese_welch.png)

*Figure 7: bias (top) and standard deviation (bottom) of the estimate for the 8 cases, without (blue) and with (orange) measurement noise. Log scale.*

**Simple periodogram (case 1).** One rectangular window over the whole record gives the finest resolution (0.0078 Hz) and a small bias (5.1 %). But nothing is averaged, so the estimate is very noisy even without measurement noise (standard deviation 53.7 %). The error comes from the truncation of the record: the responses to the inputs just before the end of the record are cut off, and this leakage term is divided by $|U(f)|$, which is random and sometimes close to zero. This gives the spikes of Figure 8.

![Welch case 1 without noise](figures/welch_cas1_sans_bruit.png)

*Figure 8: case 1, simple periodogram, without measurement noise.*

**Effect of the window (cases 2 and 3).** With the same $N = 2048$ and no overlap, the Hanning window divides the standard deviation by more than 2 (29.7 % to 13.3 %), for a similar bias (9.9 % and 10.8 %). The rectangular window has high sidelobes: the strong modal peaks leak into the whole band, and the truncation at the edges of each segment adds a large error. The Hanning window tapers the segment edges and reduces both effects. Its wider mainlobe slightly increases the bias.

![Welch case 2 without noise](figures/welch_cas2_sans_bruit.png)

*Figure 9: case 2, $N = 2048$, rectangular window, no overlap.*

![Welch case 3 without noise](figures/welch_cas3_sans_bruit.png)

*Figure 10: case 3, $N = 2048$, Hanning window, no overlap.*

**Effect of the overlap (cases 3, 4, 5).** At fixed $N = 2048$, an overlap of 0, 50 and 80 % uses 8, 15 and 35 windows. The standard deviation decreases from 13.3 % to 9.1 % and 6.8 %, while the bias stays at about 11 %: the overlap reduces the variance without changing the resolution. The gain is smaller than the number of windows suggests, because overlapping segments are correlated.

![Welch case 5 without noise](figures/welch_cas5_sans_bruit.png)

*Figure 11: case 5, $N = 2048$, Hanning window, 80 % overlap: low variance, but the resonance peaks are clipped (bias).*

**Effect of N (cases 4, 6, 7).** At 50 % overlap, going from $N = 2048$ to 4096 and 8192 refines the resolution from 0.0625 to 0.0312 and 0.0156 Hz, and the bias drops from 11.1 % to 3.5 % and 1.1 %. With $N = 2048$ the bin spacing is too coarse for the lightly damped modes: the peaks are smoothed and their height is underestimated (Figure 11, mainly at 1.736 and 2.920 Hz). This is the resolution bias. A larger $N$ means fewer windows (15, 7, 3), which normally increases the variance. Without measurement noise, the standard deviation still decreases here (9.1 %, 6.5 %, 5.6 %), because the only error source is the leakage at the segment edges, and it becomes small when the segments are much longer than the impulse response of the modes.

**Best setting without noise.** Case 8 ($N = 8192$, Hanning, 80 % overlap, 6 windows) gives the lowest error: bias 1.1 %, standard deviation 4.1 %, RMS error 4.3 %. The mean estimate is on top of the reference in gain and in phase (Figure 12).

![Welch case 8 without noise](figures/welch_cas8_sans_bruit.png)

*Figure 12: case 8, $N = 8192$, Hanning window, 80 % overlap, without measurement noise.*

### 2.5 Effect of the measurement noise (S/N = 5)

| Case | N | Window | Overlap | Windows | Bias | Std | RMS error |
|---|---|---|---|---|---|---|---|
| 1 | 16385 ($n_t$) | rect. | 0 % | 1 | 8.1 % | 84.9 % | 85.4 % |
| 2 | 2048 | rect. | 0 % | 8 | 10.5 % | 32.8 % | 35.7 % |
| 3 | 2048 | Hanning | 0 % | 8 | 11.4 % | 18.9 % | 23.3 % |
| 4 | 2048 | Hanning | 50 % | 15 | 11.2 % | 12.4 % | 18.1 % |
| 5 | 2048 | Hanning | 80 % | 35 | 11.4 % | 11.0 % | 17.4 % |
| 6 | 4096 | Hanning | 50 % | 7 | 4.0 % | 13.5 % | 14.5 % |
| 7 | 8192 | Hanning | 50 % | 3 | 2.3 % | 19.1 % | 19.3 % |
| 8 | 8192 | Hanning | 80 % | 6 | 2.2 % | 16.9 % | 17.2 % |

Comments:

- **The bias barely changes** (for example 1.1 % to 2.2 % for case 8, about 11 % in both settings for $N = 2048$). The measurement noise is added on the output and is uncorrelated with the input, so it averages out of the cross-spectrum $\hat\Phi_{uy}$, and $\hat\Phi_{uu}$ is not affected: the estimator $\hat H = \hat\Phi_{uy}/\hat\Phi_{uu}$ stays unbiased with respect to output noise.
- **The variance increases**, for every case: from 4.1 % to 16.9 % for case 8, and from 53.7 % to 84.9 % for the simple periodogram. The noise is white over 0-64 Hz, while the useful output is concentrated on the resonances, so the local signal-to-noise ratio is poor where the gain is low. The spread is largest near the anti-resonance at 1.55 Hz and towards 4 Hz, where the phase of the individual draws becomes very scattered (Figure 13).
- **The classical bias/variance trade-off on N appears.** Without noise, a larger $N$ reduced both the bias and the standard deviation. With noise, the variance is driven by the number of averaged windows: the standard deviation goes from 12.4 % ($N = 2048$, 15 windows) to 13.5 % ($N = 4096$, 7 windows) and 19.1 % ($N = 8192$, 3 windows), while the bias still decreases (11.2 %, 4.0 %, 2.3 %). The overlap remains useful (19.1 % to 16.9 % for $N = 8192$ when going from 50 to 80 %).
- **Best compromise with noise.** The lowest RMS error is obtained with case 6 ($N = 4096$, Hanning, 50 %: 14.5 %), then case 8 (17.2 %) and case 5 (17.4 %). Case 6 balances resolution and averaging. Case 8 keeps a much smaller bias (2.2 % against 4.0 %) for a slightly larger variance, so it is still the better choice if the goal is to locate the resonance peaks precisely (the flutter modes). The noise degrades the identification, but the mean of the 100 estimates still follows the reference closely (Figure 13).

![Welch case 8 with noise](figures/welch_cas8_avec_bruit.png)

*Figure 13: case 8, $N = 8192$, Hanning window, 80 % overlap, with measurement noise (S/N = 5).*

![Welch case 1 with noise](figures/welch_cas1_avec_bruit.png)

*Figure 14: case 1, simple periodogram, with measurement noise: the single-window estimate is unusable.*

## Scope

Covered:

- Part 1 in full (questions 1.1 to 1.3): white-noise autocorrelation and variance check, periodogram and power of a sinusoid, noisy sinusoid, 500-run statistics for $n_t = 512$ and $n_t = 64$.
- Part 2 in full (questions 2.1 to 2.5): response to white noise and Lyapunov variance check, reference gain and phase, the Welch estimator over 100 draws, the parametric study (simple periodogram, window, $N$, overlap) without measurement noise, and the effect of measurement noise.

Not covered:

- Parametric identification of the modes (fitting frequencies and damping ratios to the estimated transfer function): the lab stops at the non-parametric estimate. The modal values quoted above come from the reference model, not from the estimate.
- Only one measurement channel is used, as required by the handout; there is no multi-channel or coherence analysis.
- The parametric study uses the 8 cases listed above; not every combination of $N$, window and overlap is run (for example $N = 4096$ with 80 % overlap).

## Files provided by the course

The two functions in `lib/` were provided by the course: `defplot` (subplot helper, used by the script) and `tlabel` (legend helper; the script now uses standard MATLAB legends instead, so it is kept only for reference).
