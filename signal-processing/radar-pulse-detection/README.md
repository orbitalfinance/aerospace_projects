# Radar Pulse Detection with a Range Matched Filter

## Context

- **School:** ISAE-SUPAERO, Scientific Common Core, 2nd year
- **Course:** Random Signal Processing, marked seminar BE 4
- **Year:** 2021-2022
- **Authors:** Santo Mancuso and Lilian Fontalvo

## Objective

Simulate the baseband signal received by a pulsed radar from a single non-moving point target in complex white Gaussian noise. Then implement the **range matched filter**, the filter that maximises the output SNR, to locate the target in delay and range. Two transmitted waveforms are compared: a rectangular pulse and a linear-FM chirp.

## Method

**Signal model.** One pulse repetition interval $T_r$ is sampled with period $T_s$, which gives $K = \lfloor T_r/T_s \rfloor$ samples:

$$
\mathbf{x} = \alpha\,\mathbf{a} + \mathbf{n}, \qquad a_k = e_{k-k_\tau}, \qquad \mathbf{n} \sim \mathcal{CN}(0, \sigma^2 \mathbf{I}_K)
$$

- $e$ is the transmitted waveform.
- $\alpha$ is the complex attenuation of the echo.
- $\tau = k_\tau T_s$ is the round-trip delay.

**Complex AWGN generation.** $\mathbf{n} = \mathbf{n}_r + j\,\mathbf{n}_i$, where $\mathbf{n}_r$ and $\mathbf{n}_i$ are independent and both follow $\mathcal{N}(0, \tfrac{\sigma^2}{2}\mathbf{I}_K)$. In code this is `sqrt(sigma2/2)*randn(1,K)`. The empirical mean, variance and histogram are checked against the theoretical Gaussian PDF.

**Periodogram.** The noise PSD is estimated with

$$
S_n(f) = \frac{1}{K}\left|\sum_{k=0}^{K-1} n_k e^{-j2\pi k f}\right|^2
$$

The sum is computed with an FFT, and the result is plotted in dB against a frequency axis in Hz centred on 0. The axis is checked with a complex exponential at $f_0 = 1/4$ (normalised frequency).

**Range matched filter.** Its impulse response is $h_k = e^{*}_{-k}$, so it is implemented as a cross-correlation (`xcorr`, no normalisation):

$$
y_k = \breve{R}_{xe}(k) = \sum_n x_n\, e^{*}_{n-k}, \qquad k = -(K-1),\dots,K-1
$$

The lag axis is converted to delay, $\tau = kT_s$, and to range, $R = c\tau/2$. The target is located at the peak of $|y_k|$.

**Waveforms.**

| Waveform | Definition | Range resolution |
|---|---|---|
| Rectangular pulse | $e(t) = \mathbb{1}_{[0,T]}(t)$ | $\delta R = cT/2$ |
| Linear-FM chirp | $e(t) = e^{j2\pi\frac{\beta}{2}t^2}\,\mathbb{1}_{[0,T]}(t)$, with $B = \beta T$ | $\delta R \approx c/(2B)$ |

For the chirp, the matched filter output is approximately $\mathrm{sinc}(\pi B t)$.

## Theory

**Q1: PDF of each real noise vector.** With $\mathbf{C} = \tfrac{\sigma^2}{2}\mathbf{I}_K$, so that $|\mathbf{C}| = (\sigma^2/2)^K$:

$$
f(\mathbf{n}_r) = \frac{1}{(2\pi)^{K/2}|\mathbf{C}|^{1/2}} e^{-\frac{1}{2}\mathbf{n}_r^T\mathbf{C}^{-1}\mathbf{n}_r} = \frac{1}{(\pi\sigma^2)^{K/2}}\, e^{-\frac{\mathbf{n}_r^T\mathbf{n}_r}{\sigma^2}}
$$

The same expression holds for $\mathbf{n}_i$.

**Q2: joint PDF.** Because $\mathbf{n}_r$ and $\mathbf{n}_i$ are independent, the joint PDF is the product of the two marginals:

$$
f(\mathbf{n}_r, \mathbf{n}_i) = \frac{1}{(\pi\sigma^2)^{K}}\, e^{-\frac{\mathbf{n}_r^T\mathbf{n}_r + \mathbf{n}_i^T\mathbf{n}_i}{\sigma^2}}
$$

**Q3: complex Gaussian PDF.**

- (a) $(\mathbf{n}_r + j\mathbf{n}_i)^H(\mathbf{n}_r + j\mathbf{n}_i) = \mathbf{n}_r^T\mathbf{n}_r + \mathbf{n}_i^T\mathbf{n}_i$, because the cross terms $j\mathbf{n}_r^T\mathbf{n}_i - j\mathbf{n}_i^T\mathbf{n}_r$ cancel.
- (b) $|\sigma^2\mathbf{I}_K| = \sigma^{2K}$.
- (c) With $\mathbf{n} = \mathbf{n}_r + j\mathbf{n}_i$, the joint PDF becomes

$$
f(\mathbf{n}) = \frac{1}{\pi^K|\sigma^2\mathbf{I}_K|}\, e^{-\mathbf{n}^H(\sigma^2\mathbf{I}_K)^{-1}\mathbf{n}}
$$

This is the circular complex Gaussian PDF $\mathcal{CN}(\mathbf{0}, \sigma^2\mathbf{I}_K)$: its mean is $\mathbf{0}$ and its covariance matrix is $E\{\mathbf{n}\mathbf{n}^H\} = \sigma^2\mathbf{I}_K$.
- (d) Generation method: draw two independent real vectors of iid $\mathcal{N}(0, \sigma^2/2)$ samples and form $\mathbf{n} = \mathbf{n}_r + j\mathbf{n}_i$. In MATLAB: `sqrt(sigma2/2)*(randn(1,K) + 1i*randn(1,K))`.

**Q11: instantaneous frequency of the chirp.** The phase of $e(t)$ is $\varphi(t) = 2\pi\frac{\beta}{2}t^2$, so for $t \in [0, T]$

$$
f_i(t) = \frac{1}{2\pi}\frac{d\varphi}{dt} = \beta t
$$

The frequency rises linearly from $0$ to $\beta T$.

**Q12: choice of $\beta$.** The swept bandwidth is $B = f_i(T) - f_i(0) = \beta T$, so $\beta = B/T$. The script uses $B = 10/T$, which gives a time-bandwidth product $BT = 10$.

**Q10 and Q14: SNR, processing gain and resolution.** With $|e_k| = 1$ on $k_T$ samples, the peak of the output at the target lag is $\alpha\,\breve{R}_e(0) = \alpha k_T$. The noise term $\breve{R}_{ne}(k_\tau) = \mathbf{a}^H\mathbf{n}$ has variance $\sigma^2 k_T$. This gives

$$
\rho_{\text{in}} = \frac{|\alpha|^2}{\sigma^2}, \qquad \rho_{\text{out}} = \frac{|\alpha|^2 k_T^2}{\sigma^2 k_T} = \frac{|\alpha|^2 k_T}{\sigma^2}, \qquad G = k_T = \frac{T}{T_s}
$$

This is the discrete counterpart of $|\alpha|^2T/(2N_0)$. The processing gain is the same for both waveforms because they have the same energy. What changes is the mainlobe width: from peak to first null it is $T$ for the pulse (a triangle) and about $1/B$ for the chirp (a sinc). The chirp therefore improves the resolution by the compression ratio $BT$. The script measures the $-3$ dB width, the $-6$ dB width and the peak-to-first-null distance, and prints them next to $cT/2$ and $c/(2B)$.

## Parameters used in the script

| Parameter | Value |
|---|---|
| PRI $T_r$ | 1 ms |
| Pulse duration $T$ | $T_r/10$ = 100 µs |
| Sampling period $T_s$ | $T/100$ = 1 µs ($K = 1000$, $k_T = 100$) |
| Noise power $\sigma^2$ | 1 (0 dBW) |
| Target amplitude | $\lvert\alpha\rvert = 10\sigma$, phase 45° (pulse) / 30° (chirp) |
| Target delay | $k_\tau = \lfloor\sqrt{k_T (K-k_T)}\rfloor = 300$ samples, so $\tau = 300$ µs and $R = 45$ km |
| Chirp bandwidth | $B = 10/T$ = 100 kHz |

These parameters give the following theoretical resolutions:

- Rectangular pulse: $cT/2 = 15$ km.
- Chirp: $c/(2B) = 1.5$ km.

The script prints the following: the noise statistics vs theory, the estimated delay and range of the target, the measured mainlobe widths vs the theoretical resolutions, and the SNR and processing gain for both waveforms. No numerical results are listed here: the noise is random, so the values change from run to run.

## Scope

Covered (in `src/radar_pulse_detection.m`, unless noted otherwise):

- Q1 to Q3 (theory, in this README).
- Q4 to Q7: waveform, SoI, complex AWGN, noise statistics vs theory, periodogram, check of the frequency axis.
- Q9: matched filter output, and measured resolution vs $cT/2$.
- Q10 (optional): peak value, SNR in/out and processing gain, each measured vs theory.
- Q11 and Q12 (theory, in this README).
- Q13 and Q14: chirp, and measured resolution vs $1/B$ and $c/(2B)$.

Not covered:

- Q15 to Q19 (optional section 6): deramping, MTI filter, Bode plot of the MTI filter, Doppler processing and the range-Doppler movie. These questions need the measured radar data file `2017-07-27-17-07-46.mat` and the course template `deramping.m`, and neither is available in this repository.

## Folder structure

```
radar-pulse-detection/
├── README.md
└── src/
    ├── radar_pulse_detection.m              % main script (run this)
    └── radar_pulse_detection_livescript.mlx % Live Script version, with saved outputs
```

The Live Script is kept as it was originally submitted. It contains an earlier draft of the same work, so it differs from the `.m` script in three ways:

- The target is placed at the midpoint delay.
- Its chirp section still generates noise with `normrnd(0, sigma2/2)`, which passes the variance where the standard deviation is expected.
- It uses the half-bin-shifted frequency axis.

The `.m` script is the reference version.

## How to run

You need MATLAB R2021b or later, with these toolboxes:

- **Signal Processing Toolbox**, for `xcorr`.
- **Statistics and Machine Learning Toolbox**, for `normpdf`.

To run the script, type in MATLAB:

```matlab
cd radar-pulse-detection/src
radar_pulse_detection
```

The script starts with `clear; close all; clc` and needs no external data.

## Files provided by the course

None. The assignment statement (`be4-2021-2022.pdf`) is not included in this repository. Both source files were written by the students.
