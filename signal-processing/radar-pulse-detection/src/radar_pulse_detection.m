%% RADAR_PULSE_DETECTION  Range matched filtering of a pulsed radar echo in AWGN
%
% ISAE-SUPAERO, 2nd year - Random Signal Processing, marked seminar BE4
% (2021-2022). Authors: Lilian Fontalvo, Santo Mancuso.
%
% PURPOSE
%   Simulates one pulse repetition interval (PRI) of a baseband radar
%   receiving the echo of a single non-moving point target buried in
%   complex additive white Gaussian noise (AWGN), and implements the range
%   matched filter as a cross-correlation between the received signal x and
%   the transmitted waveform e:
%       x_k = alpha * e_{k - k_tau} + n_k ,   n ~ CN(0, sigma^2 I_K)
%       y_k = R_xe(k) = sum_n x_n conj(e_{n-k}),   k = -(K-1)..K-1
%   Two waveforms are studied:
%     1) a rectangular pulse of duration T   (range resolution c*T/2),
%     2) a linear frequency-modulated chirp of bandwidth B (resolution c/(2B)).
%
% INPUTS
%   None. All scenario parameters (PRI, pulse duration, sampling period,
%   noise power, target delay and complex amplitude) are set in the first
%   sections of the script.
%
% OUTPUTS
%   Figures: transmitted waveform, received signal, noise PDFs, periodograms,
%   range matched filter outputs vs. delay (s) and range (m).
%   Console: empirical noise statistics vs theory, estimated delay and
%   range of the target (location of the matched filter peak), measured
%   mainlobe widths vs theoretical resolutions, SNR before/after matched
%   filtering and processing gain.
%
% HOW TO RUN
%   Open MATLAB (R2021b or later) in this folder and type
%       radar_pulse_detection
%   Required toolboxes: Signal Processing Toolbox (xcorr),
%                       Statistics and Machine Learning Toolbox (normpdf).
%   Set SAVE_FIGURES = true to export the key figures (PNG) to ../figures.

clear; close all; clc;

SAVE_FIGURES = false;   % true: export the key figures to ../figures
rng(1);                 % fixed seed: reproducible noise realisations

%% Question 4 - Transmitted waveform (rectangular pulse)

% Waveform parameters
Tr = 1e-3;          % (s) pulse repetition interval (PRI)
T  = Tr/10;         % (s) pulse duration
Ts = T/100;         % (s) sampling period

K   = floor(Tr/Ts); % (-) number of time samples within Tr
k_T = floor(T/Ts);  % (-) number of time samples within T

% Transmitted signal
t = 0:Ts:(Tr-Ts);                   % (s) time vector over one PRI
e = [ones(1,k_T) zeros(1,K-k_T)];   % transmitted waveform e(t) = 1_[0,T](t)

% Display
fig_pulse = figure;
plot(t, e)
xlabel('Time (s)')
ylabel('$e(t)$', 'Interpreter', 'latex')
title('Transmitted waveform (rectangular pulse)')
ylim([0 1.25])

%% Question 5 - Signal of interest (SoI)

% Target: round-trip delay chosen as the geometric mean of k_T and K-k_T,
% so that the assumption T < tau < Tr - T is satisfied
k_tau = floor(sqrt(k_T*(K-k_T)));
if k_tau <= k_T || k_tau >= K-k_T
    error('Erroneous round-trip delay: T < tau < Tr - T is not satisfied.');
end

% Noise power
sigma2 = 1;         % (W) sigma^2 = 0 dBW

% Complex target amplitude (propagation attenuation + phase shift)
phase = 45;                                         % (deg)
alpha = 10*sqrt(sigma2)*exp(1i*phase*pi/180);

% Delayed copy of the waveform: a_k = e_{k - k_tau}
a = [zeros(1,k_tau) e(1:K-k_tau)];

SoI = alpha*a;

% Display of the SoI alone (no noise): a delayed rectangular pulse scaled
% by the complex amplitude alpha (real and imaginary parts)
% (arg(alpha) = 45 deg, so the real and imaginary parts are equal: the
% imaginary part is drawn dashed to keep both curves visible)
figure;
plot(t, real(SoI), 'LineWidth', 2.5); hold on
plot(t, imag(SoI), '--', 'LineWidth', 1.5);
xlabel('Time (s)')
ylabel('$\alpha\,a(t)$', 'Interpreter', 'latex')
legend('$\Re(\alpha a)$', '$\Im(\alpha a)$', 'Interpreter', 'latex')
title('Signal of interest \alpha a (rectangular pulse, arg \alpha = 45 deg)')
ylim([-1 1.2*abs(alpha)])

%% Question 6 - Complex AWGN and received signal

% n = n_r + j n_i with n_r, n_i ~ N(0, sigma^2/2 I_K) independent
% => n ~ CN(0, sigma^2 I_K)
n_r = sqrt(sigma2/2)*randn(1,K);
n_i = sqrt(sigma2/2)*randn(1,K);
n   = complex(n_r, n_i);

% Whole received signal
x = SoI + n;

% Display
fig_rx_pulse = figure;
plot(t, real(x)); hold on
plot(t, imag(x));
xlabel('Time (s)')
ylabel('$x(t)$', 'Interpreter', 'latex')
legend('$\Re(x)$', '$\Im(x)$', 'Interpreter', 'latex')
title('Received signal (rectangular pulse)')

%% Question 7(a) - First-order noise statistics (ergodicity)

% Empirical mean and variance
m_r = mean(n_r);    % real part
m_i = mean(n_i);    % imaginary part
v_r = var(n_r);     % real part
v_i = var(n_i);     % imaginary part

fprintf('Theoretical mean = 0, theoretical variance = sigma^2/2 = %.2f\n', sigma2/2);
fprintf('Empirical mean (real part):          %.2f\n', m_r);
fprintf('Empirical mean (imaginary part):     %.2f\n', m_i);
fprintf('Empirical variance (real part):      %.2f\n', v_r);
fprintf('Empirical variance (imaginary part): %.2f\n', v_i);

% Comparison with the theory: for K iid N(0, s2) samples (s2 = sigma^2/2),
% the standard deviation of the sample mean is sqrt(s2/K) and that of the
% sample variance is about s2*sqrt(2/(K-1))
s2      = sigma2/2;
std_m   = sqrt(s2/K);
std_v   = s2*sqrt(2/(K-1));
fprintf('\n%-16s %10s %10s %10s\n', '', 'measured', 'theory', '|err|/std');
fprintf('%-16s %10.4f %10.4f %10.2f\n', 'mean (real)', m_r, 0, abs(m_r)/std_m);
fprintf('%-16s %10.4f %10.4f %10.2f\n', 'mean (imag)', m_i, 0, abs(m_i)/std_m);
fprintf('%-16s %10.4f %10.4f %10.2f\n', 'variance (real)', v_r, s2, abs(v_r-s2)/std_v);
fprintf('%-16s %10.4f %10.4f %10.2f\n', 'variance (imag)', v_i, s2, abs(v_i-s2)/std_v);
if all([abs(m_r) abs(m_i)]/std_m < 3) && all(abs([v_r v_i]-s2)/std_v < 3)
    fprintf(['Conclusion: all deviations are below 3 standard errors, the ' ...
             'first-order statistics agree with N(0, sigma^2/2).\n']);
else
    fprintf(['Conclusion: at least one deviation exceeds 3 standard errors ' ...
             '(unlikely, about 1%% of runs): re-run or increase K.\n']);
end

% Points at which the theoretical Gaussian PDF is evaluated
tab_n = -5*sqrt(sigma2/2):0.01:5*sqrt(sigma2/2);

fig_pdf = figure;
subplot(2,1,1)
histogram(n_r, 'Normalization', 'pdf'); hold on        % empirical PDF
plot(tab_n, normpdf(tab_n, 0, sqrt(sigma2/2)), 'LineWidth', 1.5);  % theoretical PDF
xlabel('$n_r$', 'Interpreter', 'latex')
ylabel('$f(n_r \mid \sigma^2)$', 'Interpreter', 'latex')
title('Noise PDF (real part)')
legend('Empirical', 'Theoretical')

subplot(2,1,2)
histogram(n_i, 'Normalization', 'pdf'); hold on
plot(tab_n, normpdf(tab_n, 0, sqrt(sigma2/2)), 'LineWidth', 1.5);
xlabel('$n_i$', 'Interpreter', 'latex')
ylabel('$f(n_i \mid \sigma^2)$', 'Interpreter', 'latex')
title('Noise PDF (imaginary part)')
legend('Empirical', 'Theoretical')

%% Question 7(b,c) - Noise PSD estimated with the periodogram

% Periodogram S_n(f) = |sum_k n_k exp(-j 2 pi k f)|^2 / K, computed by FFT
Sn = abs(fft(n)).^2/K;

% Frequency axis in Hz, centred on 0 (matches the bin ordering of fftshift
% for both even and odd K)
f_Hz = ((0:K-1) - floor(K/2))/(K*Ts);

fig_psd = figure;
subplot(2,1,1)
plot(f_Hz, 10*log10(fftshift(Sn)))
xlabel('Frequency (Hz)')
ylabel('$S_n(f)$ (dB)', 'Interpreter', 'latex')
title('Periodogram of the noise (theory: flat at 10log_{10}\sigma^2 = 0 dB)')

%% Question 7(d) - Check of the frequency axis with a complex exponential

% c_k = gamma exp(j 2 pi f0 k) with normalised frequency f0 = (K/4)/K,
% i.e. a line expected at f0/Ts = 1/(4 Ts) Hz
gamma = 100;
f0    = (K/4)/K;
cc    = gamma*exp(1i*2*pi*f0*(0:K-1));
Scn   = abs(fft(cc + n)).^2/K;

subplot(2,1,2)
plot(f_Hz, 10*log10(fftshift(Scn))); hold on
xline(f0/Ts, '--r', 'Expected f_0/T_s', 'LabelOrientation', 'horizontal', ...
      'LabelVerticalAlignment', 'top', 'LabelHorizontalAlignment', 'left');
[~, i_line] = max(fftshift(Scn));
fprintf('\nPeriodogram check: line found at %.4g Hz, expected f0/Ts = %.4g Hz\n', ...
        f_Hz(i_line), f0/Ts);
fprintf('Noise periodogram: mean level = %.2f dB (theory 10*log10(sigma^2) = %.2f dB)\n', ...
        10*log10(mean(Sn)), 10*log10(sigma2));
xlabel('Frequency (Hz)')
ylabel('$S_{c+n}(f)$ (dB)', 'Interpreter', 'latex')
title('Periodogram of complex exponential + noise')

%% Question 9 - Range matched filter (rectangular pulse)

c = 3e8;    % (m/s) speed of light

% Matched filter output as a cross-correlation (no normalisation)
R_xe = xcorr(x, e);     % received signal (echo + noise)
R_ae = xcorr(a, e);     % noise-free delayed waveform only (no alpha, no noise)

% Lag vectors
tab_tau = (-(K-1):(K-1))*Ts;    % (s) round-trip delay (fast time)
tab_r   = tab_tau*c/2;          % (m) range

% Target delay / range estimated from the location of the correlation peak
[~, i_max] = max(abs(R_xe));
fprintf('\nRectangular pulse: true delay = %.3g s (range %.3g m)\n', k_tau*Ts, k_tau*Ts*c/2);
fprintf('Rectangular pulse: estimated delay = %.3g s (range %.3g m)\n', tab_tau(i_max), tab_r(i_max));
fprintf('Theoretical range resolution c*T/2 = %.3g m\n', c*T/2);

% Display matched filter output with noise
figure;
subplot(2,1,1)
plot(tab_tau, abs(R_xe))
xlabel('Round-trip delay $\tau$ (s)', 'Interpreter', 'latex')
ylabel('$|\breve{R}_{xe}(\tau)|$', 'Interpreter', 'latex')
title('Range matched filter output (rectangular pulse)')

subplot(2,1,2)
plot(tab_r, abs(R_xe))
xlabel('Range $R$ (m)', 'Interpreter', 'latex')
ylabel('$|\breve{R}_{xe}(\tau)|$', 'Interpreter', 'latex')
title('Range matched filter output (rectangular pulse)')

% Display matched filter output for the noise-free echo (x = a); the
% dashed lines mark tau +- T (range R +- c*T/2): first nulls of the triangle
fig_mf_pulse = figure;
subplot(2,1,1)
plot(tab_tau, abs(R_ae)); hold on
xline(k_tau*Ts + [-T T], '--r');
xlabel('Round-trip delay $\tau$ (s)', 'Interpreter', 'latex')
ylabel('$|\breve{R}_{ae}(\tau)|$', 'Interpreter', 'latex')
title('Range matched filter output, noise-free echo (dashed: \tau \pm T)')

subplot(2,1,2)
plot(tab_r, abs(R_ae)); hold on
xline((k_tau*Ts + [-T T])*c/2, '--r');
xlabel('Range $R$ (m)', 'Interpreter', 'latex')
ylabel('$|\breve{R}_{ae}(\tau)|$', 'Interpreter', 'latex')
title('Same output vs range (dashed: R \pm cT/2 = R \pm 15 km)')

%% Question 9(c) - Measured mainlobe width (rectangular pulse)

% The ideal output is a triangle of half-width T (base 2T). The range
% resolution T is the distance from the peak to the first null, which is
% also the full width at half amplitude (-6 dB) of the triangle.
[~, i_pk0] = max(abs(R_ae));        % noise-free peak
[~, i_pk ] = max(abs(R_xe));        % noisy peak
w3_pulse   = level_width(R_xe, i_pk, 1/sqrt(2), Ts);   % -3 dB, noisy output
w6_pulse   = level_width(R_xe, i_pk, 1/2, Ts);         % -6 dB, noisy output
wn_pulse   = first_null_distance(R_ae, i_pk0, Ts);     % peak to first null, noise-free

fprintf('\nRectangular pulse: measured mainlobe on the matched filter output\n');
fprintf('  -3 dB width (noisy)             = %.3g s = %.3g m\n', w3_pulse, w3_pulse*c/2);
fprintf('  -6 dB width (noisy)             = %.3g s = %.3g m\n', w6_pulse, w6_pulse*c/2);
fprintf('  peak to first null (noise-free) = %.3g s = %.3g m\n', wn_pulse, wn_pulse*c/2);
fprintf('  theory: T = %.3g s, c*T/2 = %.3g m (-3 dB width of a triangle = 0.586 T)\n', T, c*T/2);

%% Question 10 (optional) - Peak value, SNR and processing gain (rectangular pulse)

% (a) At the target lag the matched filter output is
%     y_{k_tau} = alpha*R_e(0) + R_ne(k_tau), with R_e(0) = sum |e_k|^2 = k_T,
%     so the expected peak magnitude is about |alpha|*k_T.
i_tau   = k_tau + K;                % index of lag k_tau in the xcorr output
R_ne    = xcorr(n, e);              % noise-only output of the matched filter
lag_ok  = K:(2*K-k_T);              % lags 0..K-k_T: full overlap of n and e
fprintf('\nQuestion 10 (rectangular pulse)\n');
fprintf('  (a) peak |y(k_tau)| = %.1f, theory |alpha|*k_T = %.1f\n', ...
        abs(R_xe(i_tau)), abs(alpha)*k_T);

% (b) SNR before matched filtering (one sample): |alpha|^2 / sigma^2
snr_in_th   = abs(alpha)^2/sigma2;
snr_in_meas = abs(alpha)^2/mean(abs(n).^2);
% (c) SNR after matched filtering at k_tau: |alpha k_T|^2 / (sigma^2 k_T)
%     = |alpha|^2 k_T / sigma^2, since R_ne(k_tau) = a^H n has variance sigma^2 k_T
snr_out_th   = abs(alpha)^2*k_T/sigma2;
snr_out_meas = abs(alpha*R_ae(i_tau))^2/mean(abs(R_ne(lag_ok)).^2);
fprintf('  (b) SNR in  = %.2f dB (theory %.2f dB)\n', 10*log10(snr_in_meas), 10*log10(snr_in_th));
fprintf('  (c) SNR out = %.2f dB (theory %.2f dB)\n', 10*log10(snr_out_meas), 10*log10(snr_out_th));
% (d) Processing gain = SNR out / SNR in = k_T = T/Ts (energy of e / noise power per sample)
fprintf('  (d) processing gain = %.2f dB (theory 10*log10(k_T) = %.2f dB)\n', ...
        10*log10(snr_out_meas/snr_in_meas), 10*log10(k_T));

%% Question 13 - Influence of the waveform: linear FM chirp

% e(t) = exp(j 2 pi (beta/2) t^2) 1_[0,T](t): instantaneous frequency
% f(t) = beta t, so the swept (synthetic) bandwidth is B = beta T
B    = 10/T;        % (Hz) chirp bandwidth
beta = B/T;         % (Hz/s) chirp rate

% Transmitted signal
e = [ones(1,k_T) zeros(1,K-k_T)].*exp(1i*pi*beta*t.^2);

% Received signal (new target phase, same delay)
phase = 30;                                         % (deg)
alpha = 10*sqrt(sigma2)*exp(1i*phase*pi/180);
a     = [zeros(1,k_tau) e(1:K-k_tau)];
SoI   = alpha*a;

% New realisation of the complex AWGN, n ~ CN(0, sigma^2 I_K)
n_r = sqrt(sigma2/2)*randn(1,K);
n_i = sqrt(sigma2/2)*randn(1,K);
n   = complex(n_r, n_i);

x = SoI + n;

% Display (zoom on [0, 2T]: e(t) is zero for t > T)
fig_chirp = figure;
subplot(2,1,1)
plot(t, real(e)); hold on
plot(t, imag(e));
xlabel('Time (s)')
ylabel('$e(t)$', 'Interpreter', 'latex')
legend('$\Re(e)$', '$\Im(e)$', 'Interpreter', 'latex')
title('Transmitted waveform (chirp), zoom on [0, 2T]')
xlim([0 2*T]); ylim([-1.25 1.25])
subplot(2,1,2)
plot(t(1:k_T), beta*t(1:k_T))
xlabel('Time (s)')
ylabel('$f_i(t) = \beta t$ (Hz)', 'Interpreter', 'latex')
title('Instantaneous frequency of the chirp (0 to B)')
xlim([0 2*T])

figure;
plot(t, real(x)); hold on
plot(t, imag(x));
xlabel('Time (s)')
ylabel('$x(t)$', 'Interpreter', 'latex')
legend('$\Re(x)$', '$\Im(x)$', 'Interpreter', 'latex')
title('Received signal (chirp)')

% Periodogram of the received signal: the chirp occupies [0, B]
Sx = abs(fft(x)).^2/K;
fig_psd_chirp = figure;
plot(f_Hz, 10*log10(fftshift(Sx))); hold on
xline([0 B], '--r', {'0', 'B'}, 'LabelOrientation', 'horizontal');
xlabel('Frequency (Hz)')
ylabel('$S_x(f)$ (dB)', 'Interpreter', 'latex')
title('Periodogram of the received signal (chirp): band [0, B]')

% Range matched filter
R_xe2 = xcorr(x, e);

[~, i_max] = max(abs(R_xe2));
fprintf('\nChirp: estimated delay = %.3g s (range %.3g m)\n', tab_tau(i_max), tab_r(i_max));
fprintf('Theoretical range resolution c/(2B) = %.3g m\n', c/(2*B));

% Question 14(a): range resolution of the chirp
fprintf('Question 14(a): resolution 1/B = %.3g s, i.e. c/(2B) = %.3g m\n', 1/B, c/(2*B));

figure;
subplot(2,1,1)
plot(tab_tau, abs(R_xe2))
xlabel('Round-trip delay $\tau$ (s)', 'Interpreter', 'latex')
ylabel('$|\breve{R}_{xe}(\tau)|$', 'Interpreter', 'latex')
title('Range matched filter output (chirp)')

subplot(2,1,2)
plot(tab_r, abs(R_xe2))
xlabel('Range $R$ (m)', 'Interpreter', 'latex')
ylabel('$|\breve{R}_{xe}(\tau)|$', 'Interpreter', 'latex')
title('Range matched filter output (chirp)')

%% Question 14 - Comparison of range resolution: rectangular pulse vs chirp

fig_cmp = figure;
subplot(2,1,1)
plot(tab_tau, abs(R_xe)); hold on
plot(tab_tau, abs(R_xe2));
xlabel('Round-trip delay $\tau$ (s)', 'Interpreter', 'latex')
ylabel('$|\breve{R}_{xe}(\tau)|$', 'Interpreter', 'latex')
legend('Rectangular pulse', 'Chirp')
title('Range matched filter output: waveform comparison')

subplot(2,1,2)
plot(tab_r/1e3, abs(R_xe)); hold on
plot(tab_r/1e3, abs(R_xe2));
xlabel('Range $R$ (km)', 'Interpreter', 'latex')
ylabel('$|\breve{R}_{xe}(\tau)|$', 'Interpreter', 'latex')
legend('Rectangular pulse', 'Chirp')
title('Zoom around the target (R = 45 km)')
xlim((k_tau*Ts + [-2 2]*T)*c/2/1e3)

%% Question 14(b) - Measured mainlobe width (chirp) and comparison

% The chirp output is close to k_T*sinc(pi B t): first nulls at +-1/B,
% -3 dB width about 0.886/B. The noise-free reference uses the chirp echo.
R_ae2 = xcorr(a, e);
[~, i_pk0] = max(abs(R_ae2));
[~, i_pk ] = max(abs(R_xe2));
w3_chirp   = level_width(R_xe2, i_pk, 1/sqrt(2), Ts);
w6_chirp   = level_width(R_xe2, i_pk, 1/2, Ts);
wn_chirp   = first_null_distance(R_ae2, i_pk0, Ts);

fprintf('\nChirp: measured mainlobe on the matched filter output\n');
fprintf('  -3 dB width (noisy)             = %.3g s = %.3g m\n', w3_chirp, w3_chirp*c/2);
fprintf('  -6 dB width (noisy)             = %.3g s = %.3g m\n', w6_chirp, w6_chirp*c/2);
fprintf('  peak to first null (noise-free) = %.3g s = %.3g m\n', wn_chirp, wn_chirp*c/2);
fprintf('  theory: 1/B = %.3g s, c/(2B) = %.3g m (-3 dB width of a sinc = 0.886/B)\n', 1/B, c/(2*B));

% Same SNR analysis as in Question 10 for the chirp: |e_k| = 1 on [0, T]
% so the energy, and hence the processing gain, is still k_T. The chirp
% improves the resolution by the time-bandwidth product B*T (pulse
% compression ratio) without changing the SNR gain.
i_tau   = k_tau + K;
R_ne2   = xcorr(n, e);
snr_in  = abs(alpha)^2/mean(abs(n).^2);
snr_out = abs(alpha*R_ae2(i_tau))^2/mean(abs(R_ne2(lag_ok)).^2);
fprintf('  processing gain = %.2f dB (theory 10*log10(k_T) = %.2f dB)\n', ...
        10*log10(snr_out/snr_in), 10*log10(k_T));
fprintf('  resolution ratio (pulse/chirp), peak to first null = %.2f (time-bandwidth B*T = %.0f)\n', ...
        wn_pulse/wn_chirp, B*T);

%% Export of the key figures (optional)

if SAVE_FIGURES
    figDir = fullfile(fileparts(fileparts(mfilename('fullpath'))), 'figures');
    if ~exist(figDir, 'dir'), mkdir(figDir); end
    figList = {fig_rx_pulse,  'received_signal_pulse';
               fig_pdf,       'noise_pdf';
               fig_psd,       'noise_periodogram';
               fig_mf_pulse,  'matched_filter_pulse';
               fig_chirp,     'chirp_waveform';
               fig_psd_chirp, 'chirp_periodogram';
               fig_cmp,       'matched_filter_comparison'};
    for i = 1:size(figList,1)
        exportgraphics(figList{i,1}, fullfile(figDir, [figList{i,2} '.png']), 'Resolution', 110);
    end
    fprintf('\n%d figures saved in %s\n', size(figList,1), figDir);
end

%% Local functions

function w = level_width(y, i_pk, level, Ts)
% LEVEL_WIDTH  Width (s) of the mainlobe of |y| around index i_pk, measured
% where |y| crosses level*|y(i_pk)| (level = 1/sqrt(2) for -3 dB, 1/2 for
% -6 dB). Crossings are refined by linear interpolation between samples.
y   = abs(y);
thr = level*y(i_pk);
iL = i_pk;
while iL > 1 && y(iL-1) >= thr
    iL = iL - 1;
end
iR = i_pk;
while iR < numel(y) && y(iR+1) >= thr
    iR = iR + 1;
end
pL = iL;
if iL > 1
    pL = (iL-1) + (thr - y(iL-1))/(y(iL) - y(iL-1));
end
pR = iR;
if iR < numel(y)
    pR = iR + (y(iR) - thr)/(y(iR) - y(iR+1));
end
w = (pR - pL)*Ts;
end

function d = first_null_distance(y, i_pk, Ts)
% FIRST_NULL_DISTANCE  Mean distance (s) between the peak of |y| at i_pk
% and the first local minimum on each side (first nulls of the mainlobe).
% Intended for noise-free outputs.
% Values below tol*peak are treated as exact zeros (xcorr is computed by
% FFT, so the zero part of the triangle carries ~1e-15 round-off ripples).
y   = abs(y);
tol = 1e-9*y(i_pk);
iL = i_pk;
while iL > 1 && y(iL-1) < y(iL) && y(iL) > tol
    iL = iL - 1;
end
iR = i_pk;
while iR < numel(y) && y(iR+1) < y(iR) && y(iR) > tol
    iR = iR + 1;
end
d = (iR - iL)/2*Ts;
end
