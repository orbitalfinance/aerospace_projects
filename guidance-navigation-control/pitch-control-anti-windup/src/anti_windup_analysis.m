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
%                without (sys2.slx) and with (sys4.slx) anti-windup.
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
end

%% 4a. Anti-windup: Nyquist plots for several kaw (Q3.2, sys5.slx)
figure; hold on;
kawList = 0.1:0.2:0.9;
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
% sys2.slx: saturated actuator, no anti-windup (step theta_c = 0.8)
% sys4.slx: saturated actuator with anti-windup gain kaw (step theta_c = 1)
% Open the Scope blocks to see the responses.
if RUN_SIMULATIONS
    open_system('sys2');
    sim('sys2');

    kaw = kaw_opt;
    open_system('sys4');
    sim('sys4');
end
