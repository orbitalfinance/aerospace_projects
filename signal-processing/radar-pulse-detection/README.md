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

The script prints the estimated delay and range of the target for both waveforms. No numerical results are listed here: the noise is random, so the values change from run to run.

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
