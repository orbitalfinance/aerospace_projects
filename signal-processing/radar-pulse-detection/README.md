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

**Q10 and Q14: SNR, processing gain and resolution (theory).** With $|e_k| = 1$ on $k_T$ samples, the peak of the output at the target lag is $\alpha\,\breve{R}_e(0) = \alpha k_T$. The noise term $\breve{R}_{ne}(k_\tau) = \mathbf{a}^H\mathbf{n}$ has variance $\sigma^2 k_T$. This gives

$$
\rho_{\text{in}} = \frac{|\alpha|^2}{\sigma^2}, \qquad \rho_{\text{out}} = \frac{|\alpha|^2 k_T^2}{\sigma^2 k_T} = \frac{|\alpha|^2 k_T}{\sigma^2}, \qquad G = k_T = \frac{T}{T_s}
$$

This is the discrete counterpart of $|\alpha|^2T/(2N_0)$. The processing gain is the same for both waveforms because they have the same energy. What changes is the mainlobe width: from peak to first null it is $T$ for the pulse (a triangle) and about $1/B$ for the chirp (a sinc). The chirp therefore improves the resolution by the compression ratio $BT$. The script measures the $-3$ dB width, the $-6$ dB width and the peak-to-first-null distance, and prints them next to $cT/2$ and $c/(2B)$ (see Results).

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

The noise generator is seeded (`rng(1)`), so every run prints the same numbers. All values below are copied from the console output of the script.

## Results

### Q4 to Q6: waveform, SoI and received signal

The received signal over one PRI shows the delayed pulse ($\tau = 300$ µs, $k_\tau = 300$) with $|\alpha| = 10$, so $\Re(\alpha a) = \Im(\alpha a) = 10\cos 45° \approx 7.07$ on $[\tau, \tau+T]$, on top of the complex noise. With a 20 dB input SNR the echo is already visible by eye.

![Received signal, rectangular pulse](figures/received_signal_pulse.png)

*Figure 1: received signal $x = \alpha a + n$ (real and imaginary parts) for the rectangular pulse.*

### Q7: noise statistics and periodogram

**(a) First-order statistics.** Theory: mean 0, variance $\sigma^2/2 = 0.5$ for each of $n_r$ and $n_i$ ($K = 1000$ samples).

| Quantity | Measured | Theory | Deviation / standard error |
|---|---|---|---|
| mean of $n_r$ | -0.0094 | 0 | 0.42 |
| mean of $n_i$ | 0.0563 | 0 | 2.52 |
| variance of $n_r$ | 0.4985 | 0.5 | 0.07 |
| variance of $n_i$ | 0.5539 | 0.5 | 2.41 |

The standard errors are $\sqrt{(\sigma^2/2)/K}$ for the mean and $(\sigma^2/2)\sqrt{2/(K-1)}$ for the variance. All deviations are below 3 standard errors, so the first-order statistics agree with $\mathcal{N}(0, \sigma^2/2)$. The normalised histograms follow the theoretical Gaussian PDF (Figure 2).

![Noise PDF](figures/noise_pdf.png)

*Figure 2: empirical PDF (normalised histogram) of $n_r$ and $n_i$ against the theoretical $\mathcal{N}(0, 1/2)$ PDF.*

**(b, c) Periodogram.** The periodogram of the noise is flat, as expected for a white noise, and fluctuates by several dB around its mean (one realisation, no averaging). Its mean level is **0.23 dB**, against $10\log_{10}\sigma^2 = 0$ dB. The frequency axis spans $[-1/(2T_s), 1/(2T_s)) = [-500, 500)$ kHz with a bin of $1/(KT_s) = 1$ kHz.

**(d) Check of the frequency axis.** With $c_k = \gamma e^{j2\pi f_0 k}$, $f_0 = 1/4$ and $\gamma = 100$, the periodogram has a single line at **250 kHz**, which is exactly the expected $f_0/T_s = 2.5\times10^5$ Hz.

![Noise periodogram](figures/noise_periodogram.png)

*Figure 3: periodogram of the noise (top) and of the complex exponential plus noise (bottom); the dashed line marks the expected frequency $f_0/T_s$.*

### Q9: range matched filter, rectangular pulse

The peak of $|y_k|$ gives an estimated delay of **0.0003 s** and a range of **45 km**, equal to the true values. The noise-free output is a triangle of half-width $T$ centred on $\tau$ (Figure 4). The dashed lines at $\tau \pm T$ (range $R \pm 15$ km) fall exactly on its first nulls.

**(c) Resolution.** Measured on the matched filter output:

| Width | Measured | Theory |
|---|---|---|
| -3 dB width (noisy output) | 58.7 µs (8.8 km) | $0.586\,T$ = 58.6 µs |
| -6 dB width (noisy output) | 100 µs (15 km) | $T$ = 100 µs |
| Peak to first null (noise-free) | 100 µs (15 km) | $T$ = 100 µs, $cT/2$ = 15 km |

The resolution $\delta R = cT/2 = 15$ km is verified: two targets closer than 15 km would produce overlapping triangles.

![Matched filter output, rectangular pulse](figures/matched_filter_pulse.png)

*Figure 4: noise-free range matched filter output against delay (top) and range (bottom); dashed lines at $\tau \pm T$, i.e. $R \pm cT/2$.*

### Q10 (optional): peak value, SNR and processing gain

| Quantity | Measured | Theory |
|---|---|---|
| (a) peak $\lvert y_{k_\tau}\rvert$ | 1008.0 | $\lvert\alpha\rvert k_T = 1000$ |
| (b) SNR before matched filtering | 19.77 dB | $\lvert\alpha\rvert^2/\sigma^2$ = 20.00 dB |
| (c) SNR after matched filtering | 39.13 dB | $\lvert\alpha\rvert^2 k_T/\sigma^2$ = 40.00 dB |
| (d) processing gain | 19.36 dB | $10\log_{10}k_T$ = 20.00 dB |

(a) The peak is $\alpha\breve{R}_e(0) + \breve{R}_{ne}(k_\tau)$ with $\breve{R}_e(0) = \sum_k |e_k|^2 = k_T = 100$: the deterministic part is 1000, and the noise term (standard deviation $\sigma\sqrt{k_T} = 10$) explains the remaining 8. The measured SNRs use the empirical noise power of this realisation. After matched filtering, the noise power is estimated on the 901 full-overlap lags of $\breve{R}_{ne}$, but these lags are correlated over $k_T = 100$ samples, so they contain only about 9 independent values. A deviation below 1 dB from the theoretical gain is therefore expected from a single realisation.

### Q11 and Q12

See the Theory section: $f_i(t) = \beta t$ and $\beta = B/T$. The script plots the instantaneous frequency, which rises linearly from 0 to $B = 100$ kHz over the pulse (Figure 5).

![Chirp waveform](figures/chirp_waveform.png)

*Figure 5: transmitted chirp (real and imaginary parts, zoom on $[0, 2T]$) and its instantaneous frequency $\beta t$.*

### Q13: chirp

**(a)** The target is again found at **0.0003 s**, i.e. **45 km**.

**(b)** The periodogram of the received signal shows a plateau between the dashed lines at 0 and $B = 100$ kHz (Figure 6), which confirms that the frequency axis is correctly set and that the chirp sweeps $[0, B]$. The plateau is about 20 dB above the 0 dB noise floor: the echo energy $|\alpha|^2 k_T = 10^4$ is spread over $B/(1/(KT_s)) = 100$ bins, which gives $10^4/100 = 100$, i.e. 20 dB.

![Chirp periodogram](figures/chirp_periodogram.png)

*Figure 6: periodogram of the received chirp signal; dashed lines at 0 and $B$.*

### Q14: range resolution with the chirp

**(a)** The output is close to $k_T\,\mathrm{sinc}(\pi B t)$, so the resolution is $1/B$ = **10 µs** in delay, i.e. $c/(2B)$ = **1.5 km** in range.

**(b)** Measured on the matched filter output:

| Width | Measured | Theory |
|---|---|---|
| -3 dB width (noisy output) | 8.65 µs (1.3 km) | $0.886/B$ = 8.86 µs |
| -6 dB width (noisy output) | 12.3 µs (1.85 km) | $1.21/B$ = 12.1 µs |
| Peak to first null (noise-free) | 11 µs (1.65 km) | $1/B$ = 10 µs |

The first null is slightly further than $1/B$ because the sinc is only an approximation for a finite time-bandwidth product. The exact autocorrelation of the chirp is $|\breve{R}_e(t)| \propto (T-|t|)\,|\mathrm{sinc}(\pi B t(1-|t|/T))|$, whose first null satisfies $Bt(1 - t/T) = 1$, i.e. $t = 11.3$ µs for $BT = 10$. The measured value (11 µs, on the 1 µs sampling grid) matches it.

The processing gain of the chirp is **20.30 dB** (theory 20.00 dB): it is the same as for the rectangular pulse, because both waveforms have the same energy $k_T$. The resolution improves by a factor **9.09** (peak to first null, pulse / chirp), close to the time-bandwidth product $BT = 10$. Pulse compression therefore gives the fine resolution of a short pulse with the energy (and the detection SNR) of a long one. The price is the range sidelobes of the sinc (Figure 7).

![Matched filter comparison](figures/matched_filter_comparison.png)

*Figure 7: range matched filter output for the rectangular pulse and the chirp, over the full lag axis (top) and zoomed around the target (bottom).*

## Scope

Covered (in `src/radar_pulse_detection.m`, unless noted otherwise):

- Q1 to Q3 (theory, in this README).
- Q4 to Q7: waveform, SoI, complex AWGN, noise statistics vs theory, periodogram, check of the frequency axis.
- Q9: matched filter output, and measured resolution vs $cT/2$.
- Q10 (optional): peak value, SNR in/out and processing gain, each measured vs theory.
- Q11 and Q12 (theory, in this README, and plot of the instantaneous frequency).
- Q13 and Q14: chirp, periodogram check, and measured resolution vs $1/B$ and $c/(2B)$.

The assignment has no Question 8 (the numbering jumps from 7 to 9).

Not covered:

- Q15 to Q19 (optional section 6, experimental data): deramping, MTI filter, Bode plot of the MTI filter, Doppler processing and the range-Doppler movie. These questions process the measured radar file `2017-07-27-17-07-46.mat` from the RALF radar, which is not available (it is not part of the course archive), so they cannot be done.

## Folder structure

```
radar-pulse-detection/
├── README.md
├── figures/                                 % key figures (PNG) used in this README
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

The script starts with `clear; close all; clc` and needs no external data. It runs in under a minute in batch mode (42 s measured) and produces 12 figures. Set `SAVE_FIGURES = true` at the top of the script to export the key figures to `figures/`.

## Files provided by the course

None. The assignment statement (`be4-2021-2022.pdf`) is not included in this repository. Both source files were written by the students.
