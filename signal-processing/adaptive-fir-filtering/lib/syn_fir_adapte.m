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
% Comparison of the FIR filter G with the duct F
%--------------------------------------------------------------------------
if flagt == 1
    figure;

    % Bode diagrams of F and G
    subplot(121);
    bode(sysFc, sysGd);
    grid on;
    legend('F', 'G', 'Location', 'Best');

    % Impulse responses of F and G (G: response to a unit discrete pulse)
    subplot(13,2,[4 12]);
    YGimp = filter(riG, 1, [1; zeros(N-1,1)]);
    TGimp = (0:length(YGimp)-1)'*dt;
    plot(Tc, riFc); hold on;
    stairs(TGimp, YGimp); grid on;
    legend('F impulse response', 'G impulse response', 'Location', 'Best');
    xlabel('Time (seconds)');
    title('Time Response');

    % Step responses of F and G
    subplot(13,2,[18 26]);
    [YFstep, TFstep] = step(sysFc);
    YGstep = filter(riG, 1, ones(N,1));
    TGstep = (0:length(YGstep)-1)'*dt;
    plot(TFstep, YFstep); hold on;
    stairs(TGstep, YGstep); grid on;
    legend('F step response', 'G step response', 'Location', 'Best');
    xlabel('Time (seconds)');

    % Figure title
    axes('Units', 'normalized', 'Position', ...
        [0.01 0.96 0.98 0.01], 'Visible', 'Off');
    text('Units', 'normalized', ...
        'Position', [0.3 0], ...
        'String', '\bf ANTI-NOISE FIR FILTER MATCHED TO \sigma_{b_s}=0', ...
        'HorizontalAlignment', 'center');

    drawnow;
end
