%% ANTI_WINDUP_ANALYSIS - PID tuning, rate saturation and anti-windup design
%
% Purpose : Full analysis of the pitch-attitude loop with a rate-saturated
%           actuator:
%             1. linear PID check (open-loop margins, closed-loop poles),
%             2. 4-gain PID implementation (sys1.slx), kc = kp/2, and
%                influence of kc on poles and zeros (Q1.3-1.4),
%             3. describing-function (first-harmonic) analysis of the
%                limit cycle caused by the actuator saturation (sys3.slx),
%             4. anti-windup gain kaw: Nyquist plots of the linear part
%                seen by the saturation (sys5.slx) for negative and positive
%                kaw, and search for the kaw that maximises the limit-cycle
%                amplitude x0, i.e. the size of the stability domain,
%             5. time simulations of the saturated loop without (sys2.slx)
%                and with (sys4.slx) anti-windup: sweeps over the step
%                amplitude theta_c, search of the critical amplitude by
%                bisection, measured limit cycle vs first-harmonic
%                prediction, comparison of several kaw.
% Inputs  : models/WindUP_2.slx, sys1.slx, sys2.slx, sys3.slx, sys4.slx,
%           sys5.slx. The models read the workspace variables
%           p_A, p_B, p_C, p_D, kp, ki, kd, kc and kaw defined below.
% Outputs : printed margins, poles, limit-cycle frequency, period and
%           amplitude (predicted and simulated), optimal kaw, critical
%           step amplitudes; figures (optionally saved as PNG in figures/).
% How to run: run this file (F5) from any folder. RUN_SIMULATIONS = false
%           skips the Simulink time simulations (Section 5).
% Requires: Control System Toolbox, Simulink.
%
% Note on model names: the assignment calls the analysis model "sys4" and
% the simulation model "sys5". In this project it is the other way round:
%   sys5.slx = linear part seen by the saturation (input: saturation output,
%              output: saturation input) -> used with linmod,
%   sys4.slx = closed-loop simulation with saturation and anti-windup.
%
% Logged outputs (root Outports, Dataset format):
%   sys2.slx: 1 theta, 2 saturation input 10(delta_c - delta_r),
%             3 saturation output (deflection rate), 4 delta_r
%   sys4.slx: 1 theta, 2 q, 3 saturation input, 4 saturation output,
%             5 delta_r

clear; close all; clc;

rootDir = fileparts(fileparts(mfilename('fullpath')));
addpath(fullfile(rootDir, 'models'));

RUN_SIMULATIONS = true;    % false: skip the sys2/sys4 time simulations
SAVE_FIGURES    = false;   % true: write the key figures to figures/*.png
figDir = fullfile(rootDir, 'figures');

%% 1. Linear PID check (Q1.1)
A = tf(1, [0.1 1]);                   % actuator 1/(1+0.1s)
P = tf(5, [1 0 -1]);                  % pitch dynamics theta/delta_r = 5/(s^2-1)
C = 0.8*tf([1 2 1], [1 0]);           % PID: 0.8 (1+s)^2 / s

L = C*A*P;                            % open-loop transfer function

% Closed loop obtained from the Simulink model (L(s) in unity feedback)
[a, b, c, d] = linmod('WindUP_2');
T_slx = ss(a, b, c, d);
T_cl  = feedback(L, 1);               % same closed loop computed directly
fprintf('\n=== 1. Linear PID check ===\n');
fprintf('Closed-loop poles from WindUP_2.slx: %s\n', mat2str(sort(eig(T_slx)).', 4));
fprintf('Closed-loop poles from feedback(L,1): %s\n', mat2str(sort(pole(T_cl)).', 4));

figure; bode(L); grid on; title('Open loop L(s) = C(s)A(s)P(s)');
figure; bode(T_cl); grid on; title('Closed loop \theta/\theta_c (unity feedback)');

%% 2. 4-gain PID implementation (Q1.3, sys1.slx)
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

fprintf('\n=== 2. 4-gain implementation (sys1.slx) ===\n');
[a1, b1, c1, d1] = linmod('sys1');
fprintf('Closed-loop poles of sys1.slx (kc = %.2f):\n', kc);
damp(a1)

%% 2b. Influence of kc on poles and zeros (Q1.4, transfer functions only)
% 4-gain law (sys1.slx): delta_c = kc theta_c + ki/s (theta_c - theta) - kp theta - kd q
% With Act(s)P(s) = 50/((s+10)(s^2-1)) = N/D and q = s theta:
%   theta/theta_c = N (kc s + ki) / (s D + N (kd s^2 + kp s + ki))
% The denominator does not depend on kc (poles unchanged); the closed-loop
% zero is at s = -ki/kc (no finite zero for kc = 0).
% The unity-feedback loop of Q1.1 has numerator N (kd s^2 + kp s + ki): it
% also differentiates theta_c (term kd s theta_c), which the 4-gain scheme
% does not do. Both are equivalent when d(theta_c)/dt = 0.
N_AP = 50;
D_AP = conv([1 10], [1 0 -1]);
den_cl = conv([1 0], D_AP) + [0 0 N_AP*[kd kp ki]];
kcList = [0, kp/4, kp/2, kp];
fprintf('\nInfluence of kc (4-gain loop):\n');
figure; hold on;
legKc = cell(1, numel(kcList));
for i = 1:numel(kcList)
    kc_i = kcList(i);
    T_kc = tf(N_AP*[kc_i ki], den_cl);
    S_kc = stepinfo(T_kc);
    fprintf('kc = %.2f: poles = %s | zeros = %s | overshoot = %.1f %% | settling time (2%%) = %.2f s\n', ...
            kc_i, mat2str(pole(T_kc).', 4), mat2str(zero(T_kc).', 4), S_kc.Overshoot, S_kc.SettlingTime);
    [yk, tk] = step(T_kc, 6);
    plot(tk, yk, 'LineWidth', 1.2);
    legKc{i} = sprintf('k_c = %.2f', kc_i);
end
S_ref = stepinfo(T_cl);
fprintf('Unity feedback C(s) (Q1.1, kd s theta_c term included): overshoot = %.1f %%, settling time = %.2f s\n', ...
        S_ref.Overshoot, S_ref.SettlingTime);
grid on; legend(legKc, 'Location', 'southeast');
xlabel('t [s]'); ylabel('\theta [rad]');
title('4-gain loop: step response for several k_c (same poles)');
save_fig(SAVE_FIGURES, figDir, 'kc_influence');

%% 3. Describing-function analysis of the saturated loop (Q2.3, sys3.slx)
[a, b, c, d] = linmod('sys3');
G0 = -ss(a, b, c, d);                 % mind the sign: linear part seen by the saturation
L_sat = 1;                            % saturation level
fprintf('\n=== 3. First-harmonic analysis without anti-windup (sys3.slx) ===\n');
fprintf('Poles of G(s): %s\n', mat2str(sort(pole(G0)).', 4));

% Imaginary part of G(j omega) on a reduced frequency window (Section 4 of
% the assignment): its zero gives the limit-cycle frequency
om = 2:0.1:12;                        % [rad/s]
[~, imG] = nyquist(G0, om);
imG = squeeze(imG);
[om_c, reG_c] = real_axis_crossing(G0, 1:0.01:50);
figure; plot(om, imG, 'LineWidth', 1.2); grid on; hold on;
yline(0, 'k-');
plot(om_c, 0, 'ro', 'MarkerFaceColor', 'r');
xlabel('\omega [rad/s]'); ylabel('Im G(j\omega)');
title(sprintf('Imaginary part of G(j\\omega): zero at \\omega_c = %.3f rad/s', om_c));

% First-harmonic prediction: the limit cycle occurs where G(j omega)
% crosses the negative real axis, with -1/N(x0) = Re G(j omega_c).
% x0 is the amplitude of the signal at the saturation input, i.e. the
% actuator rate demand 10 (delta_c - delta_r).
N_c = -1/reG_c;
x0_c = 4*L_sat/(pi*N_c);              % approximation x0 >> L
% Exact describing function of the unit-slope saturation, for comparison:
% N(x) = (2/pi) (asin(L/x) + (L/x) sqrt(1 - (L/x)^2)) for x > L
Nsat = @(x) (2/pi)*(asin(L_sat./x) + (L_sat./x).*sqrt(1 - (L_sat./x).^2));
x0_exact = fzero(@(x) Nsat(x) - N_c, [L_sat*(1 + 1e-9), 1e6]);
T_c = 2*pi/om_c;
fprintf('Real-axis crossing: omega_c = %.3f rad/s, Re G(j omega_c) = %.3f\n', om_c, reG_c);
fprintf('Predicted limit-cycle period 2*pi/omega_c = %.3f s\n', T_c);
fprintf('Equivalent saturation gain N = %.4f -> predicted amplitude x0 = %.3f (4L/(pi N)), %.3f (exact DF)\n', ...
        N_c, x0_c, x0_exact);
fprintf('N(x) decreases with x: a larger oscillation sees a smaller gain, so the limit cycle is unstable.\n');

% Nyquist plot of G (the integrators make |G| infinite at omega = 0, so the
% plot is drawn on a finite frequency range and zoomed on the crossing)
omN = logspace(log10(0.5), 2, 2000);
[reN, imN] = nyquist(G0, omN);
figure; plot(squeeze(reN), squeeze(imN), 'LineWidth', 1.2); hold on; grid on;
plot([-40 -1], [0 0], 'r-', 'LineWidth', 2.5);
plot(reG_c, 0, 'ko', 'MarkerFaceColor', 'k');
text(reG_c, 1.2, sprintf('  \\omega_c = %.2f rad/s\n  Re G = %.2f', om_c, reG_c));
xlim([-15 2]); ylim([-10 10]);
xlabel('Re G(j\omega)'); ylabel('Im G(j\omega)');
legend('G(j\omega), \omega \in [0.5, 100] rad/s', '-1/N(x), x \geq L', 'Crossing', 'Location', 'southwest');
title('Nyquist plot of G(s) seen by the saturation (no anti-windup)');
save_fig(SAVE_FIGURES, figDir, 'nyquist_no_antiwindup');

%% 4a. Anti-windup: Nyquist plots for several kaw (Q3.1-3.2, sys5.slx)
kawList = [-0.4 -0.2 0 0.1 0.3 0.5 0.9 2];   % negative values included (Q3.2)
om = 1:0.01:50;
fprintf('\n=== 4. Anti-windup gain kaw (sys5.slx) ===\n');
figure; hold on;
cols = lines(numel(kawList));
legendText = cell(1, numel(kawList));
for i = 1:numel(kawList)
    kaw = kawList(i);                 % read by sys5.slx (gain block "kaw")
    [a, b, c, d] = linmod('sys5');
    G = -ss(a, b, c, d);
    [reG, imG] = nyquist(G, om);
    plot(squeeze(reG), squeeze(imG), 'Color', cols(i, :), 'LineWidth', 1.1);
    [om_k, re_k] = real_axis_crossing(G, om);
    plot(re_k, 0, 'o', 'Color', cols(i, :), 'MarkerFaceColor', cols(i, :), 'HandleVisibility', 'off');
    fprintf('kaw = %5.2f: unstable poles of G = %d | crossing omega = %.3f rad/s, Re G = %.3f, N = %.4f, x0 = %.3f\n', ...
            kaw, sum(real(pole(G)) > 1e-9), om_k, re_k, -1/re_k, -4*L_sat*re_k/pi);
    legendText{i} = sprintf('k_{aw} = %g', kaw);
end
plot([-40 -1], [0 0], 'k-', 'LineWidth', 2);
legendText{end+1} = '-1/N(x)';
xlim([-12 2]); ylim([-8 8]); grid on;
xlabel('Re G(j\omega)'); ylabel('Im G(j\omega)');
legend(legendText, 'Location', 'eastoutside');
title('Linear part seen by the saturation vs k_{aw} (\omega = 1..50 rad/s)');
save_fig(SAVE_FIGURES, figDir, 'nyquist_vs_kaw');

%% 4b. Optimal anti-windup gain (Q3.3)
% For each kaw, find the real-axis crossing Re G(j\omega_c) and the
% equivalent saturation gain N = -1/Re G. The amplitude of the limit cycle
% is x0 = 4L/(pi N) (large-amplitude approximation of the saturation
% describing function, L = 1). Minimising N maximises x0, i.e. the size of
% the stability domain.
kawV = 0:0.025:1;
N = zeros(size(kawV));
for i = 1:numel(kawV)
    kaw = kawV(i);
    [a2, b2, c2, d2] = linmod('sys5');
    G = -ss(a2, b2, c2, d2);
    [~, re_k] = real_axis_crossing(G, om);
    N(i) = -1/re_k;
end
x0 = 4*L_sat./(pi*N);

[~, ind] = min(N);
kaw_opt = kawV(ind);
fprintf('Optimal anti-windup gain on the grid [0, 1]: kaw = %.3f (Nmin = %.4f, x0 = %.3f)\n', kaw_opt, N(ind), x0(ind));
fprintf('For comparison, kaw = 0: N = %.4f, x0 = %.3f; kaw = 1: N = %.4f, x0 = %.3f\n', N(1), x0(1), N(end), x0(end));

figure;
subplot(2, 1, 1);
plot(kawV, N, 'LineWidth', 1.2); hold on; grid on;
plot(kaw_opt, N(ind), 'ro', 'MarkerFaceColor', 'r');
xlabel('k_{aw}'); ylabel('N_{min} = -1/Re G(j\omega_c)');
title('Equivalent saturation gain at the limit cycle');
subplot(2, 1, 2);
plot(kawV, x0, 'LineWidth', 1.2); hold on; grid on;
plot(kaw_opt, x0(ind), 'ro', 'MarkerFaceColor', 'r');
xlabel('k_{aw}'); ylabel('x_0 = 4L/(\pi N_{min})');
title(sprintf('Predicted limit-cycle amplitude (maximum at k_{aw} = %.3f)', kaw_opt));
save_fig(SAVE_FIGURES, figDir, 'kaw_optimisation');

%% 5. Time simulations (Q2.2, Q2.4 and Q3.4)
% sys2.slx: saturated actuator, no anti-windup (step theta_c at t = 1 s)
% sys4.slx: saturated actuator with anti-windup gain kaw (step at t = 0)
% The step amplitude and kaw are passed through Simulink.SimulationInput
% objects, so the .slx files are never modified by this script.
if RUN_SIMULATIONS
    Tsim = 40;                        % [s] simulation length
    fprintf('\n=== 5. Time simulations ===\n');

    % --- Q2.2: sys2, several step amplitudes ---------------------------
    thcList = [0.2 0.5 0.7 0.8 0.9];
    figure;
    subplot(2, 1, 1); hold on;
    legThc = cell(1, numel(thcList));
    for i = 1:numel(thcList)
        r = run_case('sys2', thcList(i), [], Tsim);
        plot(r.t, r.theta, 'LineWidth', 1.1);
        legThc{i} = sprintf('\\theta_c = %g', thcList(i));
        if strcmp(r.status, 'converges')
            fprintf('sys2, theta_c = %.2f: %s, peak saturation input = %.2f (saturated if > 1)\n', ...
                    thcList(i), r.status, max(abs(r.satIn)));
        else
            fprintf('sys2, theta_c = %.2f: %s\n', thcList(i), r.status);
        end
    end
    grid on; ylim([-1 3]); xlim([0 15]);
    legend(legThc, 'Location', 'northeast');
    xlabel('t [s]'); ylabel('\theta [rad]');
    title('sys2: rate-saturated actuator, no anti-windup');
    subplot(2, 1, 2); hold on;
    r = run_case('sys2', 0.7, [], Tsim);
    plot(r.t, r.satIn, 'LineWidth', 1.1);
    plot(r.t, r.satOut, 'LineWidth', 1.4);
    plot(r.t, r.deltaR, 'LineWidth', 1.1);
    grid on; xlim([0 15]);
    legend('rate demand 10(\delta_c-\delta_r)', 'saturated rate d\delta_r/dt', '\delta_r [rad]', 'Location', 'northeast');
    xlabel('t [s]'); ylabel('actuator signals');
    title('sys2, \theta_c = 0.7: actuator rate saturated at \pm1 during the transient');
    save_fig(SAVE_FIGURES, figDir, 'sys2_step_amplitudes');

    % --- Q2.4: critical amplitude and simulated limit cycle (sys2) --------
    [thLo, thHi, rLo, rHi] = find_critical('sys2', [], 0.5, 1.0, 1e-7, Tsim);
    cyc = measure_cycle(rLo, rHi);
    fprintf('\nsys2: critical step amplitude theta_c* = %.6f (converges below, diverges above)\n', thLo);
    fprintf('sys2: just above theta_c*: %s\n', rHi.status);
    fprintf('Simulated limit cycle (theta_c = theta_c*, %d periods before the trajectories split):\n', cyc.nPer);
    fprintf('   period = %.3f s (omega = %.3f rad/s), amplitude at the saturation input = %.3f\n', ...
            cyc.period, 2*pi/cyc.period, cyc.ampSatIn);
    fprintf('   amplitude of theta around theta_c = %.3f rad\n', cyc.ampTheta);
    fprintf('First-harmonic prediction: period = %.3f s (omega = %.3f rad/s), x0 = %.3f (approx.), %.3f (exact DF)\n', ...
            T_c, om_c, x0_c, x0_exact);
    fprintf('Relative error: period %.1f %%, amplitude %.1f %% (exact DF)\n', ...
            100*(cyc.period - T_c)/T_c, 100*(cyc.ampSatIn - x0_exact)/x0_exact);

    figure;
    subplot(2, 1, 1); hold on;
    plot(rLo.t, rLo.theta, 'LineWidth', 1.1);
    plot(rHi.t, rHi.theta, '--', 'LineWidth', 1.1);
    grid on; ylim([-1 3]); xlim([0 25]);
    legend(sprintf('\\theta_c = %.5f (converges)', thLo), sprintf('\\theta_c = %.5f (diverges)', thHi), 'Location', 'northwest');
    xlabel('t [s]'); ylabel('\theta [rad]');
    title('sys2 at the critical step amplitude: trajectory close to the unstable limit cycle');
    subplot(2, 1, 2); hold on;
    plot(rLo.t, rLo.satIn, 'LineWidth', 1.1);
    yline([x0_exact -x0_exact], 'r--', 'LineWidth', 1.2);
    xline(cyc.tWin, 'k:');
    grid on; ylim([-1.5 1.5]*x0_exact); xlim([0 25]);
    legend('saturation input (\theta_c = \theta_c^*)', sprintf('\\pm x_0 predicted (%.2f)', x0_exact), ...
           'Location', 'southwest');
    xlabel('t [s]'); ylabel('10(\delta_c - \delta_r)');
    title(sprintf('Measured: T = %.2f s, amplitude %.2f | predicted: T = %.2f s, x_0 = %.2f', ...
          cyc.period, cyc.ampSatIn, T_c, x0_exact));
    save_fig(SAVE_FIGURES, figDir, 'sys2_limit_cycle');

    % --- Q3.4: sys4 with and without anti-windup ---------------------------
    kawSim = [0, kaw_opt, 2];
    thcList4 = [1.0 1.5 3.0];
    figure;
    for j = 1:numel(thcList4)
        subplot(numel(thcList4), 1, j); hold on;
        legKaw = cell(1, numel(kawSim));
        for i = 1:numel(kawSim)
            r = run_case('sys4', thcList4(j), kawSim(i), Tsim);
            plot(r.t, r.theta, 'LineWidth', 1.1);
            legKaw{i} = sprintf('k_{aw} = %.3g', kawSim(i));
            S4 = stepinfo(r.theta, r.t, thcList4(j));
            if strcmp(r.status, 'converges')
                fprintf('sys4, theta_c = %.1f, kaw = %.3f: %s, overshoot = %.1f %%, settling time (2%%) = %.2f s\n', ...
                        thcList4(j), kawSim(i), r.status, S4.Overshoot, S4.SettlingTime);
            else
                fprintf('sys4, theta_c = %.1f, kaw = %.3f: %s\n', thcList4(j), kawSim(i), r.status);
            end
        end
        yline(thcList4(j), 'k:', 'HandleVisibility', 'off');
        grid on; ylim([-0.5 2]*thcList4(j)); xlim([0 20]);
        legend(legKaw, 'Location', 'eastoutside');
        ylabel('\theta [rad]');
        title(sprintf('sys4: step \\theta_c = %g', thcList4(j)));
    end
    xlabel('t [s]');
    save_fig(SAVE_FIGURES, figDir, 'sys4_time_responses');

    % Actuator signals for theta_c = 1 without and with anti-windup
    figure;
    kawAct = [0, kaw_opt];
    for i = 1:numel(kawAct)
        r = run_case('sys4', 1.0, kawAct(i), Tsim);
        subplot(2, 1, i); hold on;
        plot(r.t, r.satIn, 'LineWidth', 1.1);
        plot(r.t, r.satOut, 'LineWidth', 1.4);
        plot(r.t, r.theta, 'LineWidth', 1.1);
        grid on; xlim([0 15]); ylim([-8 8]);
        legend('rate demand 10(\delta_c-\delta_r)', 'saturated rate', '\theta [rad]', 'Location', 'eastoutside');
        ylabel('signals');
        title(sprintf('sys4, \\theta_c = 1, k_{aw} = %.3g', kawAct(i)));
    end
    xlabel('t [s]');
    save_fig(SAVE_FIGURES, figDir, 'sys4_actuator');

    % --- Stability domain in theta_c vs kaw (critical step amplitude) -------
    kawDom = [-0.2 0 0.1 kaw_opt 0.5 1 2 5];
    thcCrit = zeros(size(kawDom));
    x0Dom = zeros(size(kawDom));
    fprintf('\nCritical step amplitude of sys4 vs kaw (bisection, tolerance 1e-3):\n');
    for i = 1:numel(kawDom)
        kaw = kawDom(i);
        [a2, b2, c2, d2] = linmod('sys5');
        [~, re_k] = real_axis_crossing(-ss(a2, b2, c2, d2), om);
        x0Dom(i) = -4*L_sat*re_k/pi;
        thcCrit(i) = find_critical('sys4', kaw, 0.2, 20, 1e-3, Tsim);
        fprintf('kaw = %5.3f: theta_c* = %6.3f | first-harmonic x0 = %.3f\n', kaw, thcCrit(i), x0Dom(i));
    end
    kaw = kaw_opt;

    % kaw values are not evenly spaced: they are plotted at equally spaced
    % positions with their value as tick label
    figure;
    xk = 1:numel(kawDom);
    yyaxis left;
    plot(xk, thcCrit, 'o-', 'LineWidth', 1.2);
    ylabel('critical step \theta_c^* [rad] (simulation)');
    yyaxis right;
    plot(xk, x0Dom, 's--', 'LineWidth', 1.2);
    ylabel('x_0 (first-harmonic prediction)');
    xticks(xk); xticklabels(compose('%.3g', kawDom)); xlim([0.5 numel(kawDom) + 0.5]);
    grid on; xlabel('k_{aw} (non-uniform spacing)');
    legend('\theta_c^*: largest step that still converges', 'x_0: predicted limit-cycle amplitude', 'Location', 'northwest');
    title('Simulated stability limit vs predicted limit-cycle amplitude');
    save_fig(SAVE_FIGURES, figDir, 'stability_domain_vs_kaw');
end

%% Local functions
function [om_c, re_c] = real_axis_crossing(G, om)
% First crossing of the negative real axis by G(j omega) on the grid om
% (sign change of Im G with Re G < 0), refined by linear interpolation.
    [reG, imG] = nyquist(G, om);
    reG = squeeze(reG);
    imG = squeeze(imG);
    idx = find(diff(sign(imG)) ~= 0 & reG(1:end-1) < 0, 1);
    if isempty(idx)
        om_c = NaN;
        re_c = NaN;
        return;
    end
    s = imG(idx)/(imG(idx) - imG(idx+1));
    om_c = om(idx) + s*(om(idx+1) - om(idx));
    re_c = reG(idx) + s*(reG(idx+1) - reG(idx));
end

function r = run_case(model, thc, kaw, Tsim)
% Simulate sys2 or sys4 for a step amplitude thc (and gain kaw for sys4).
% Returns theta, actuator signals and a status string.
    in = Simulink.SimulationInput(model);
    in = in.setBlockParameter([model '/Step'], 'After', num2str(thc, 10));
    in = in.setModelParameter('StopTime', num2str(Tsim), 'MaxStep', '0.01');
    if ~isempty(kaw)
        in = in.setVariable('kaw', kaw);
        k = [1 3 4 5];                % sys4 ports: theta, sat in, sat out, delta_r
    else
        k = [1 2 3 4];                % sys2 ports
    end
    simOut = sim(in);
    yout = simOut.get('yout');
    ts = yout.getElement(k(1)).Values;
    r.t = ts.Time;
    r.theta  = squeeze(ts.Data);
    r.satIn  = squeeze(yout.getElement(k(2)).Values.Data);
    r.satOut = squeeze(yout.getElement(k(3)).Values.Data);
    r.deltaR = squeeze(yout.getElement(k(4)).Values.Data);
    r.thc = thc;
    % Classification on the last 5 s of the simulation
    last = r.t > r.t(end) - 5;
    err = abs(r.theta(last) - thc);
    if max(err) < 0.01*max(thc, 0.1) && max(abs(r.satIn(last))) < 1
        r.status = 'converges';
    elseif max(abs(r.theta)) > 10*thc + 10
        r.status = 'diverges';
    else
        r.status = 'sustained oscillation';
    end
end

function [thLo, thHi, rLo, rHi] = find_critical(model, kaw, lo, hi, tol, Tsim)
% Bisection on the step amplitude: largest theta_c for which the loop
% still converges. Returns hi if the loop converges up to hi.
    rLo = run_case(model, lo, kaw, Tsim);
    rHi = run_case(model, hi, kaw, Tsim);
    if ~strcmp(rLo.status, 'converges')
        thLo = NaN; thHi = lo; return;
    end
    if strcmp(rHi.status, 'converges')
        thLo = hi; thHi = Inf; return;
    end
    while hi - lo > tol
        mid = (lo + hi)/2;
        rMid = run_case(model, mid, kaw, Tsim);
        if strcmp(rMid.status, 'converges')
            lo = mid; rLo = rMid;
        else
            hi = mid; rHi = rMid;
        end
    end
    thLo = lo;
    thHi = hi;
end

function cyc = measure_cycle(rLo, rHi)
% Period and amplitude of the oscillation followed by the two trajectories
% that bracket the critical amplitude, before they split: this oscillation
% is the (unstable) limit cycle. Uses complete periods of the saturation
% input between upward zero crossings, excluding the first one (transient).
    t = rLo.t;
    xHi = interp1(rHi.t, rHi.theta, t);
    tSplit = t(find(abs(rLo.theta - xHi) > 0.05, 1));
    u = rLo.satIn;
    up = find(u(1:end-1) < 0 & u(2:end) >= 0);
    tUp = t(up) - u(up).*(t(up+1) - t(up))./(u(up+1) - u(up));
    tUp = tUp(tUp < tSplit);
    tUp = tUp(2:end);                 % skip the transient after the step
    cyc.nPer = numel(tUp) - 1;
    cyc.tWin = [tUp(1) tUp(end)];
    cyc.period = mean(diff(tUp));
    w = t >= tUp(1) & t <= tUp(end);
    cyc.ampSatIn = (max(u(w)) - min(u(w)))/2;
    cyc.ampTheta = (max(rLo.theta(w)) - min(rLo.theta(w)))/2;
end

function save_fig(doSave, figDir, name)
% Save the current figure as PNG in figures/ when SAVE_FIGURES is true.
    if doSave
        exportgraphics(gcf, fullfile(figDir, [name '.png']), 'Resolution', 110);
    end
end
