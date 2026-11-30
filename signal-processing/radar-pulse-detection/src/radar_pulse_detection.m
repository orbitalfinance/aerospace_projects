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
%   Console: empirical noise statistics, estimated delay and range of the
%   target (location of the matched filter peak).
%
% HOW TO RUN
%   Open MATLAB (R2021b or later) in this folder and type
%       radar_pulse_detection
%   Required toolboxes: Signal Processing Toolbox (xcorr),
%                       Statistics and Machine Learning Toolbox (normpdf).

clear; close all; clc;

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
figure;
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

%% Question 6 - Complex AWGN and received signal

% n = n_r + j n_i with n_r, n_i ~ N(0, sigma^2/2 I_K) independent
% => n ~ CN(0, sigma^2 I_K)
n_r = sqrt(sigma2/2)*randn(1,K);
n_i = sqrt(sigma2/2)*randn(1,K);
n   = complex(n_r, n_i);

% Whole received signal
x = SoI + n;

% Display
figure;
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

% Points at which the theoretical Gaussian PDF is evaluated
tab_n = -5*sqrt(sigma2/2):0.01:5*sqrt(sigma2/2);

figure;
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

figure;
plot(f_Hz, 10*log10(fftshift(Sn)))
xlabel('Frequency (Hz)')
ylabel('$S_n(f)$ (dB)', 'Interpreter', 'latex')
title('Periodogram of the noise')

%% Question 7(d) - Check of the frequency axis with a complex exponential

% c_k = gamma exp(j 2 pi f0 k) with normalised frequency f0 = (K/4)/K,
% i.e. a line expected at f0/Ts = 1/(4 Ts) Hz
gamma = 100;
f0    = (K/4)/K;
cc    = gamma*exp(1i*2*pi*f0*(0:K-1));
Scn   = abs(fft(cc + n)).^2/K;

figure;
plot(f_Hz, 10*log10(fftshift(Scn)))
xline(f0/Ts, '--r', 'Expected f_0/T_s');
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

% Display matched filter output for the noise-free echo (x = a)
figure;
subplot(2,1,1)
plot(tab_tau, abs(R_ae))
xlabel('Round-trip delay $\tau$ (s)', 'Interpreter', 'latex')
ylabel('$|\breve{R}_{ae}(\tau)|$', 'Interpreter', 'latex')
title('Range matched filter output, noise-free echo')

subplot(2,1,2)
plot(tab_r, abs(R_ae))
xlabel('Range $R$ (m)', 'Interpreter', 'latex')
ylabel('$|\breve{R}_{ae}(\tau)|$', 'Interpreter', 'latex')
title('Range matched filter output, noise-free echo')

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

% Display
figure;
plot(t, real(e)); hold on
plot(t, imag(e));
xlabel('Time (s)')
ylabel('$e(t)$', 'Interpreter', 'latex')
legend('$\Re(e)$', '$\Im(e)$', 'Interpreter', 'latex')
title('Transmitted waveform (chirp)')
ylim([-1.25 1.25])

figure;
plot(t, real(x)); hold on
plot(t, imag(x));
xlabel('Time (s)')
ylabel('$x(t)$', 'Interpreter', 'latex')
legend('$\Re(x)$', '$\Im(x)$', 'Interpreter', 'latex')
title('Received signal (chirp)')

% Periodogram of the received signal: the chirp occupies [0, B]
Sx = abs(fft(x)).^2/K;
figure;
plot(f_Hz, 10*log10(fftshift(Sx)))
xlabel('Frequency (Hz)')
ylabel('$S_x(f)$ (dB)', 'Interpreter', 'latex')
title('Periodogram of the received signal (chirp)')

% Range matched filter
R_xe2 = xcorr(x, e);

[~, i_max] = max(abs(R_xe2));
fprintf('\nChirp: estimated delay = %.3g s (range %.3g m)\n', tab_tau(i_max), tab_r(i_max));
fprintf('Theoretical range resolution c/(2B) = %.3g m\n', c/(2*B));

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

figure;
subplot(2,1,1)
plot(tab_tau, abs(R_xe2)); hold on
plot(tab_tau, abs(R_xe));
xlabel('Round-trip delay $\tau$ (s)', 'Interpreter', 'latex')
ylabel('$|\breve{R}_{xe}(\tau)|$', 'Interpreter', 'latex')
legend('Chirp', 'Rectangular pulse')
title('Range matched filter output: waveform comparison')

subplot(2,1,2)
plot(tab_r, abs(R_xe2)); hold on
plot(tab_r, abs(R_xe));
xlabel('Range $R$ (m)', 'Interpreter', 'latex')
ylabel('$|\breve{R}_{xe}(\tau)|$', 'Interpreter', 'latex')
legend('Chirp', 'Rectangular pulse')
title('Range matched filter output: waveform comparison')
