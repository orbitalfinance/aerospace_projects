function [riG] = syn_fir_adapte(canal, dt, flagt)

% [riG] = syn_fir_adapte(canal, dt, flagt);
%--------------------------------------------------------------------------
% Synthesis of the FIR filter G*_0 (optimal FIR filter when sigma_bs = 0)
%--------------------------------------------------------------------------
% canal : acoustic duct model (w, xi, g)
% dt    : sampling period (s)
% flagt : 1 to plot the comparison between F and G
%
% riG   : impulse response of the FIR filter G*_0 (column vector)
%
% Without source measurement noise the ideal rejection filter is -F, so
% G*_0 is taken as the sampled impulse response of -F (times dt), truncated
% to the settling time of F:  riG(k) = -f(k dt) dt,  k = 0..N-1.
%--------------------------------------------------------------------------

fprintf('Computing the FIR filter matched to sigma_bs = 0\n');

%--------------------------------------------------------------------------
% Continuous-time duct model F
%--------------------------------------------------------------------------

% Parameters
w  = canal.w;
xi = canal.xi;
g  = canal.g;

% State-space model of the duct (companion form)
AF = [ 0 1 ; -w^2 -2*xi*w ];
BF = [ 0 ; w^2 ];
CF = [ g 0 ];
DF = 0;
sysFc = ss(AF, BF, CF, DF);

% Impulse response (time horizon chosen automatically from the settling time)
[riFc, Tc] = impulse(sysFc);
Tcmax = Tc(end,1);

% Sampled impulse response
N      = ceil(Tcmax/dt);
Td     = (0:1:N-1)'*dt;
[riFd] = impulse(sysFc, Td);

%--------------------------------------------------------------------------
% FIR filter G*_0
%--------------------------------------------------------------------------

% Impulse response
riG = -riFd*dt;

% Discrete-time state-space realisation of the FIR filter (shift register):
%   y(k) = riG(1) u(k) + x1(k),  x_i(k+1) = x_{i+1}(k) + riG(i+1) u(k)
AG = [zeros(N-1,1) [eye(N-2,N-2); zeros(1,N-2)]];
BG = riG(2:N,1);
CG = zeros(1,N-1); CG(1,1) = 1;
DG = riG(1,1);
sysGd = ss(AG, BG, CG, DG, dt);

%--------------------------------------------------------------------------
% Frequency-domain approximation error of G*_0 (printed with the plot).
% In Simu_FIR the filter output is u_k = sum_i riG(i) s_m(k-i), i = 1..N
% (one-sample delay of the regressor) and u is held between samples
% (zero-order hold, about dt/2 of delay). Relative residual |F + G|/|F|
% at a few source frequencies, adding these effects one at a time.
%--------------------------------------------------------------------------
if flagt == 1
    wt  = [1 2 3 4 5];
    Fj  = squeeze(freqresp(sysFc, wt)).';
    kk  = (0:N-1)';
    Gt  = sum(riG.*exp(-1i*kk*wt*dt), 1);       % taps only
    Gd  = Gt.*exp(-1i*wt*dt);                   % + one-sample delay
    Gh  = Gd.*(1-exp(-1i*wt*dt))./(1i*wt*dt);   % + zero-order hold
    fprintf('Relative residual |F+G|/|F| [dB] of G*_0 (dt = %.4f s, N = %d):\n', dt, N);
    fprintf('  w [rad/s]          :%s\n', sprintf(' %7.0f', wt));
    fprintf('  taps only          :%s\n', sprintf(' %7.1f', 20*log10(abs(Fj+Gt)./abs(Fj))));
    fprintf('  + one-sample delay :%s\n', sprintf(' %7.1f', 20*log10(abs(Fj+Gd)./abs(Fj))));
    fprintf('  + zero-order hold  :%s\n', sprintf(' %7.1f', 20*log10(abs(Fj+Gh)./abs(Fj))));
end

%--------------------------------------------------------------------------
% Comparison of the FIR filter G with the duct F
%--------------------------------------------------------------------------
if flagt == 1
    figure('Position', [100 100 1100 600]);

    % Bode diagrams of F and -G (G*_0 approximates -F)
    subplot(121);
    opts = bodeoptions;
    opts.Title.String = '';
    bodeplot(sysFc, -sysGd, opts);
    grid on;
    legend('F', '-G^*_0', 'Location', 'SouthWest');

    % Impulse responses: f(t) and -g_k/dt (the FIR taps are f(k dt) dt)
    subplot(222);
    TGimp = (0:N-1)'*dt;
    plot(Tc, riFc, 'LineWidth', 1.2); hold on;
    stairs(TGimp, -riG/dt, 'LineWidth', 1); grid on;
    legend('f(t): impulse response of F', '-g_k/\Deltat: taps of G^*_0', 'Location', 'NorthEast');
    xlabel('Time [s]');
    title(sprintf('Impulse response (N = %d taps, N\\Deltat = %.2f s)', N, N*dt));

    % Step responses of F and -G
    subplot(224);
    [YFstep, TFstep] = step(sysFc);
    YGstep = filter(-riG, 1, ones(N,1));
    TGstep = (0:length(YGstep)-1)'*dt;
    plot(TFstep, YFstep, 'LineWidth', 1.2); hold on;
    stairs(TGstep, YGstep, 'LineWidth', 1); grid on;
    legend('F step response', '-G^*_0 step response', 'Location', 'SouthEast');
    xlabel('Time [s]');
    title('Step response');

    sgtitle(sprintf(['Anti-noise FIR filter G^*_0 matched to \\sigma_{b_s} = 0 ', ...
                     '(\\Deltat = %.4f s, Nyquist \\pi/\\Deltat = %.0f rad/s)'], dt, pi/dt), ...
            'FontWeight', 'bold');
    drawnow;
end
