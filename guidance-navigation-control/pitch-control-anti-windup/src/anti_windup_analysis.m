%% ANTI_WINDUP_ANALYSIS - PID tuning, rate saturation and anti-windup design
%
% Purpose : Full analysis of the pitch-attitude loop with a rate-saturated
%           actuator:
%             1. linear PID check (open-loop margins, closed-loop poles),
%             2. 4-gain PID implementation (sys1.slx), kc = kp/2,
%             3. describing-function (first-harmonic) analysis of the
%                limit cycle caused by the actuator saturation (sys3.slx),
%             4. anti-windup gain kaw: Nyquist plots of the linear part
%                seen by the saturation (sys5.slx) and search for the kaw
%                that maximises the limit-cycle amplitude x0, i.e. the size
%                of the stability domain,
%             5. (optional) time simulations of the saturated loop
%                without (sys2.slx) and with (sys4.slx) anti-windup,
%                including sweeps over the step amplitude theta_c and
%                over kaw (outputs read from simOut.yout).
%           Also: kc sweep on the linear closed loop built from transfer
%           functions (Q1.4), negative kaw in the Nyquist plots (Q3.2),
%           predicted limit-cycle amplitude without anti-windup (Q2.3).
% Inputs  : models/WindUP_2.slx, sys1.slx, sys2.slx, sys3.slx, sys4.slx,
%           sys5.slx. The models read the workspace variables
%           p_A, p_B, p_C, p_D, kp, ki, kd, kc and kaw defined below.
% Outputs : Bode/Nyquist plots, closed-loop poles, limit-cycle frequency and
%           period, curve Nmin(kaw) and x0(kaw), optimal kaw.
% How to run: run this file (F5) from any folder. Set RUN_SIMULATIONS to
%           true to also run the Simulink time simulations.
% Requires: Control System Toolbox, Simulink.
%
% Note on model names: the assignment calls the analysis model "sys4" and
% the simulation model "sys5". In this project it is the other way round:
%   sys5.slx = linear part seen by the saturation (input: saturation output,
%              output: saturation input) -> used with linmod,
%   sys4.slx = closed-loop simulation with saturation and anti-windup.

clear; close all; clc;

rootDir = fileparts(fileparts(mfilename('fullpath')));
addpath(fullfile(rootDir, 'models'));

RUN_SIMULATIONS = false;   % set to true to run sys2/sys4 time simulations

%% 1. Linear PID check (Q1.1)
A = tf(1, [0.1 1])                    % actuator 1/(1+0.1s)
P = tf(5, [1 0 -1])                   % pitch dynamics theta/delta_r = 5/(s^2-1)
C = 0.8*tf([1 2 1], [1 0]);           % PID: 0.8 (1+s)^2 / s

L = C*A*P;                            % open-loop transfer function

% Closed loop obtained from the Simulink model (L(s) in unity feedback)
[a, b, c, d] = linmod('WindUP_2');
T_slx = ss(a, b, c, d);
damp(T_slx)

% Same closed loop computed directly, for comparison
T_cl = feedback(L, 1);
damp(T_cl)

allmargin(L)                          % margins are computed on the open loop
figure; bode(L); grid on; title('Open loop L(s) = C(s)A(s)P(s)');
figure; bode(T_cl); grid on; title('Closed loop \theta/\theta_c');

%% 2. 4-gain PID implementation (Q1.3-1.4, sys1.slx)
% C(s) = 0.8 (s^2 + 2s + 1)/s = kd s + kp + ki/s
kp = 1.6;
ki = 0.8;
kd = 0.8;
kc = kp/2;    % feed-forward gain on theta_c: does not move the closed-loop
              % poles, only the zeros. kc = kp/2 removes the overshoot while
              % keeping a fast response (kc = kp is the standard PID).

% State-space plant with two outputs [theta; q] used by the State-Space block
pnum = [0 0 5; 0 5 0];
pden = [1 0 -1];
[p_A, p_B, p_C, p_D] = tf2ss(pnum, pden);

[a1, b1, c1, d1] = linmod('sys1');
damp(a1)                              % closed-loop poles of the 4-gain scheme

%% 2b. Influence of kc on poles and zeros (Q1.4, transfer functions only)
% 4-gain law (sys1.slx): delta_c = kc theta_c + ki/s (theta_c - theta) - kp theta - kd q
% With Act(s)P(s) = 50/((s+10)(s^2-1)) = N/D and q = s theta:
%   theta/theta_c = N (kc s + ki) / (s D + N (kd s^2 + kp s + ki))
% The denominator does not depend on kc (poles unchanged); the closed-loop
% zero is at s = -ki/kc (no finite zero for kc = 0).
N_AP = 50;
D_AP = conv([1 10], [1 0 -1]);
den_cl = conv([1 0], D_AP) + [0 0 N_AP*[kd kp ki]];
kcList = [0, kp/4, kp/2, kp];
figure; hold on;
legKc = cell(1, numel(kcList));
for i = 1:numel(kcList)
    kc_i = kcList(i);
    T_kc = tf(N_AP*[kc_i ki], den_cl);
    S_kc = stepinfo(T_kc);
    fprintf('kc = %.2f: poles = %s | zeros = %s | overshoot = %.1f %% | settling time (2%%) = %.2f s\n', ...
            kc_i, mat2str(pole(T_kc).', 4), mat2str(zero(T_kc).', 4), S_kc.Overshoot, S_kc.SettlingTime);
    step(T_kc, 6);
    legKc{i} = sprintf('k_c = %.2f', kc_i);
end
grid on; legend(legKc, 'Location', 'best');
title('Step response of the 4-gain loop for several k_c (poles unchanged)');

%% 3. Describing-function analysis of the saturated loop (Q2.3, sys3.slx)
[a, b, c, d] = linmod('sys3');
G = -ss(a, b, c, d);                  % mind the sign: linear part seen by the saturation
figure; nyquist(G); grid on; title('Nyquist plot of G(s) seen by the saturation');

% Zoom on a reduced frequency window around the real-axis crossing
om_min = 2;                           % [rad/s]
om_max = 12;                          % [rad/s]
stepom = (om_max - om_min)/100;
om = om_min:stepom:om_max;
[reG, imG] = nyquist(G, om);
reG = squeeze(reG);
imG = squeeze(imG);
figure; plot(om, imG); grid on;
xlabel('\omega [rad/s]'); ylabel('Im G(j\omega)');
title('Imaginary part of G(j\omega)');

% First-harmonic prediction: the limit cycle occurs where G(j\omega) crosses
% the negative real axis, with -1/N(x0) = Re G(j\omega_c)
idx = find(diff(sign(imG)) ~= 0, 1);
if ~isempty(idx)
    om_c = om(idx);
    fprintf('Real-axis crossing: omega_c = %.3f rad/s, Re G = %.3f\n', om_c, reG(idx));
    fprintf('Predicted limit-cycle period 2*pi/omega_c = %.3f s (compare with the actuator scope in sys2.slx)\n', 2*pi/om_c);

    % Q2.3/2.4 - Predicted limit-cycle amplitude without anti-windup.
    % Equivalent gain of the saturation at the crossing: N = -1/Re G(j omega_c).
    % Same formula as in Section 4b: x0 = 4L/(pi N) (valid for x0 >> L).
    % x0 is the amplitude of the signal at the saturation input, i.e. the
    % actuator rate demand 10 (delta_c - delta_r).
    L_sat = 1;                        % saturation level
    N_c = -1/reG(idx);
    if N_c > 0 && N_c < 1
        x0_c = 4*L_sat/(pi*N_c);
        % Exact describing function of the unit-slope saturation, for comparison:
        % N(x) = (2/pi) (asin(L/x) + (L/x) sqrt(1 - (L/x)^2)) for x > L
        Nsat = @(x) (2/pi)*(asin(L_sat./x) + (L_sat./x).*sqrt(1 - (L_sat./x).^2));
        x0_exact = fzero(@(x) Nsat(x) - N_c, [L_sat*(1 + 1e-9), 1e6]);
        fprintf('Equivalent saturation gain N = %.4f -> predicted limit-cycle amplitude x0 = %.3f (approx. 4L/(pi N)), %.3f (exact DF)\n', ...
                N_c, x0_c, x0_exact);
        fprintf('This limit cycle is unstable: it bounds the stability domain (larger excitations diverge).\n');
    else
        fprintf('N = %.4f is not in ]0, 1[: no limit cycle predicted by the first-harmonic method.\n', N_c);
    end
end

%% 4a. Anti-windup: Nyquist plots for several kaw (Q3.2, sys5.slx)
figure; hold on;
kawList = [-0.4 -0.2 0.1:0.2:0.9];   % negative values included (Q3.2)
legendText = cell(1, numel(kawList));
om = 1:0.1:50;
for i = 1:numel(kawList)
    kaw = kawList(i);                 % read by sys5.slx (gain block "kaw")
    [a, b, c, d] = linmod('sys5');
    G = -ss(a, b, c, d);
    nyquist(G, om);
    legendText{i} = sprintf('k_{aw} = %g', kaw);
end
xlim([-30 5]); ylim([-50 50]); grid on;
legend(legendText);
title('Nyquist plot of the linear part seen by the saturation vs k_{aw}');

%% 4b. Optimal anti-windup gain (Q3.3)
% For each kaw, find the real-axis crossing Re G(j\omega_c) and the
% equivalent saturation gain N = -1/Re G. The amplitude of the limit cycle
% is x0 = 4L/(pi N) (large-amplitude approximation of the saturation
% describing function, L = 1). Minimising N maximises x0, i.e. the size of
% the stability domain.
kawV = 0.2:0.025:0.8;
N = zeros(size(kawV));
om = 1:0.01:50;
for i = 1:numel(kawV)
    kaw = kawV(i);
    [a2, b2, c2, d2] = linmod('sys5');
    G = -ss(a2, b2, c2, d2);
    [reG, imG] = nyquist(G, om);
    reG = squeeze(reG);
    imG = squeeze(imG);
    [~, ind] = min(abs(imG));
    N(i) = -1/reG(ind);
end

L_sat = 1;                            % saturation level
x0 = 4*L_sat./(pi*N);

[~, ind] = min(N);
kaw_opt = kawV(ind);
fprintf('Optimal anti-windup gain: kaw = %.3f (Nmin = %.4f, x0 = %.3f)\n', kaw_opt, N(ind), x0(ind));

figure;
subplot(2, 1, 1);
plot(kawV, N); grid on; xlim([0.1 0.9]);
xlabel('k_{aw}'); ylabel('N_{min}');
title('Equivalent saturation gain at the limit cycle');
subplot(2, 1, 2);
plot(kawV, x0); grid on; xlim([0.1 0.9]);
xlabel('k_{aw}'); ylabel('x_0');
title('Predicted limit-cycle amplitude');

%% 5. Time simulations (Q2.2 and Q3.4) - optional
% sys2.slx: saturated actuator, no anti-windup (step theta_c = 0.8 at t = 1 s)
% sys4.slx: saturated actuator with anti-windup gain kaw (step theta_c = 1 at t = 0)
% Open the Scope blocks to see the responses.
% Logged outputs: both models save their root Outports (SaveOutput = on,
% Dataset format). Out1 = theta in both models (Out2 = q in sys4). The
% actuator signals (delta_r and saturated rate) are only connected to
% Scope blocks, so they must be viewed in the scopes.
% The step amplitude is a literal in the Step block ("After" parameter),
% so it is changed with set_param on the loaded model, then restored. The
% .slx files are never saved.
if RUN_SIMULATIONS
    open_system('sys2');
    sim('sys2');

    kaw = kaw_opt;
    open_system('sys4');
    sim('sys4');

    % Q2.2 - Saturated loop without anti-windup, several step amplitudes
    thcList = [0.2 0.5 0.7 0.8 0.9];
    afterOrig = get_param('sys2/Step', 'After');
    figure; hold on;
    legThc = cell(1, numel(thcList));
    for i = 1:numel(thcList)
        set_param('sys2/Step', 'After', num2str(thcList(i)));
        simOut = sim('sys2', 'ReturnWorkspaceOutputs', 'on');
        [tt, th] = get_output(simOut, 1);
        plot(tt, th);
        legThc{i} = sprintf('\\theta_c = %g', thcList(i));
    end
    set_param('sys2/Step', 'After', afterOrig);
    set_param('sys2', 'Dirty', 'off');
    grid on; ylim([-1 3]); legend(legThc, 'Location', 'best');
    xlabel('t [s]'); ylabel('\theta [rad]');
    title('sys2: saturated actuator, no anti-windup');

    % Q3.4 - Saturated loop with anti-windup: kaw = 0 (no anti-windup,
    % same as sys2), kaw_opt and a larger gain, for several step amplitudes
    kawSim = [0, kaw_opt, 2];
    thcList4 = [0.8 1.0 1.2];
    afterOrig = get_param('sys4/Step', 'After');
    figure;
    for j = 1:numel(thcList4)
        set_param('sys4/Step', 'After', num2str(thcList4(j)));
        subplot(numel(thcList4), 1, j); hold on;
        legKaw = cell(1, numel(kawSim));
        for i = 1:numel(kawSim)
            kaw = kawSim(i);          % read by sys4.slx (gain block "kaw")
            simOut = sim('sys4', 'ReturnWorkspaceOutputs', 'on');
            [tt, th] = get_output(simOut, 1);
            plot(tt, th);
            legKaw{i} = sprintf('k_{aw} = %.3g', kaw);
        end
        grid on; ylim([-1 3]); legend(legKaw, 'Location', 'best');
        xlabel('t [s]'); ylabel('\theta [rad]');
        title(sprintf('sys4: \\theta_c = %g', thcList4(j)));
    end
    set_param('sys4/Step', 'After', afterOrig);
    set_param('sys4', 'Dirty', 'off');
    kaw = kaw_opt;
end

%% Local functions
function [t, y] = get_output(simOut, k)
% Time and values of the k-th root Outport logged by sim
% (Dataset format, or Array format with tout as fallback).
    yout = simOut.get('yout');
    if isa(yout, 'Simulink.SimulationData.Dataset')
        ts = yout.getElement(k).Values;
        t = ts.Time;
        y = squeeze(ts.Data);
    else
        t = simOut.get('tout');
        y = yout(:, k);
    end
end
