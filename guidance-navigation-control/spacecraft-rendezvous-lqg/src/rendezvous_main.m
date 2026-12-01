%% RENDEZVOUS_MAIN - Spacecraft rendezvous: optimal approach, LQ/LQG and H-infinity control
%
% Purpose : Main script of the rendezvous design project. Relative motion of
%           a module M near a space station S on a circular orbit is
%           described by the Clohessy-Wiltshire (Hill) equations in the
%           orbital plane, state X = [z; x; zdot; xdot], input u = [phi_z; phi_x].
%             Part 1 - Minimum-energy open-loop rendezvous in fixed time
%                      T = Torb/4 (Pontryagin maximum principle, solved
%                      symbolically), 4 initial conditions, and search for
%                      the maximum initial distance reachable with an
%                      energy budget of 1.
%             Part 2 - Station keeping around X1 = [0; -10; 0; 0]:
%                      LQ state feedback, LQG, LQG/LTR, structured
%                      H-infinity synthesis with systune.
%             Part 1 also checks controllability with a single thrust,
%                      implements the closed-loop form of the optimal
%                      command (Q3.6), checks it against the open-loop
%                      solution, and computes the revenue R(t) and the
%                      Hamiltonian along the trajectory (Q3.7).
%             Part 3 - Docking simulation of the H-infinity closed loop
%                      with the Simulink model models/simu_docking.slx
%                      (rebuilt by build_docking_model.m), cross-checked
%                      with a pure MATLAB lsim simulation, and compared
%                      with the LQG/LTR controller.
% Inputs  : none (all data defined in the script).
%           Optional: set SAVE_FIGURES = true in the workspace before
%           running to export the key figures as PNG to ../figures.
% Outputs : trajectory/command plots, consumed energy, maximum reachable
%           distance, closed-loop poles, stability margins, Bode plots,
%           tuning-goal plots, docking simulation.
% How to run: run this file (F5). Part 1 uses symbolic computation, the
%           whole script takes a few minutes.
% Requires: Symbolic Math Toolbox, Control System Toolbox, Simulink.

if ~exist('SAVE_FIGURES', 'var'), SAVE_FIGURES = false; end
clearvars -except SAVE_FIGURES; close all; clc;
srcDir  = fileparts(mfilename('fullpath'));
projDir = fileparts(srcDir);
figDir  = fullfile(projDir, 'figures');
addpath(srcDir);               % build_docking_model.m
tStart = tic;

%% Part 1 - Symbolic computation of the main elements of the solution
syms w t T real       % orbital rate, time, final time (kept symbolic for now)

A = [0 0 1 0; 0 0 0 1; 3*w*w 0 0 -2*w; 0 0 2*w 0];
% Controllability: the radial thrust phi_z alone does not make the system
% controllable (C(T) is singular), the tangential thrust phi_x alone does.
% Only the tangential thrust phi_x is kept.
B = [0; 0; 0; 1];

Ea_t  = expm(A*t);             % e^(At)
Ema_t = expm(-A*t);            % e^(-At)
D_t   = Ema_t*B;               % D(t) = e^(-At) B
C_T   = int(D_t*D_t', t, 0, T);% C(T) = int_0^T D D' dtau, T = rendezvous time
C_t   = subs(C_T, T, t);       % C(t)

%% Numerical application
Torb = 5400.;                  % orbital period [s] (given)
w = 2*pi/Torb;                 % orbital rate [rad/s]
Ea_t = subs(Ea_t);             % substitute the numerical value of w
C_T  = subs(C_T);
C_t  = subs(C_t);
D_t  = subs(D_t);
T = Torb/4;                    % rendezvous time [s]
C_T = subs(C_T);               % substitute the numerical value of T
fprintf('Q4.2 - omega = %.6e rad/s, T = Torb/4 = %g s, C(T) =\n', w, T);
fprintf('   %12.5e %12.5e %12.5e %12.5e\n', double(C_T)');

%% Q2a/2b - Controllability with a single thrust direction
A_num = double(subs(A));       % numerical A (omega = 2 pi / Torb)
Bz = [0; 0; 1; 0];             % radial thrust phi_z only
Bx = [0; 0; 0; 1];             % tangential thrust phi_x only
Co_z = ctrb(A_num, Bz);
Co_x = ctrb(A_num, Bx);
rank_z = rank(Co_z);
rank_x = rank(Co_x);
fprintf('Q2a - rank of the controllability matrix with phi_z only: %d / 4 (smallest singular value %.3e)\n', ...
        rank_z, min(svd(Co_z)));
fprintf('Q2b - rank of the controllability matrix with phi_x only: %d / 4 (smallest singular value %.3e)\n', ...
        rank_x, min(svd(Co_x)));
% Exact symbolic check (independent of the numerical tolerance of rank):
% A is still the symbolic matrix in w, so the ranks hold for any w ~= 0.
A_sym = A;
fprintf('Symbolic ranks (any omega ~= 0): phi_z only -> %d, phi_x only -> %d\n', ...
        rank([Bz, A_sym*Bz, A_sym^2*Bz, A_sym^3*Bz]), ...
        rank([Bx, A_sym*Bx, A_sym^2*Bx, A_sym^3*Bx]));
if rank_z < 4 && rank_x == 4
    fprintf(['Conclusion: the system is NOT controllable with the radial thrust phi_z alone,\n' ...
             'it IS controllable with the tangential thrust phi_x alone -> phi_x is used in Part 1.\n']);
else
    fprintf('Conclusion: unexpected ranks, check the model.\n');
end

fprintf('[elapsed %.0f s: symbolic set-up]\n', toc(tStart));

%% Maximum initial distance reachable with an energy budget of 1
% Start on the station orbit (z = 0) with zero velocity at x(0) = X2 and
% increase X2 until the consumed energy -1/2 P_0' X_0 exceeds 1.
C_T_num = double(C_T);
x_step = 20;                   % search step [m]
X2 = 1000;
en = 0;
while en < 1
    X2 = X2 + x_step;
    X_0 = [0; X2; 0; 0];
    P_0 = -C_T_num\X_0;        % Eq. (4): initial adjoint vector psi_0
    en = -0.5*P_0'*X_0;        % consumed energy
end
x_max = X2 - x_step;
fprintf('Maximum initial distance |x(0)|max with energy 1: between %g and %g m\n', x_max, X2);
% The energy is a quadratic form in X0, so it scales with x(0)^2 and the
% exact limit follows from the energy of the x(0) = 1000 m case.
P_1000 = -C_T_num\[0; 1000; 0; 0];
en_1000 = -0.5*P_1000'*[0; 1000; 0; 0];
fprintf('Exact value: |x(0)|max = 1000/sqrt(E(1000 m)) = %.1f m (E(1000 m) = %.4f)\n', ...
        1000/sqrt(en_1000), en_1000);

%% Optimal open-loop trajectories for the 4 initial conditions
en_case = zeros(1, 4);         % consumed energy of each case
caseNames = {'x(0) = 1000 m', 'x(0) = -1000 m', 'z(0) = 1000 m', 'z(0) = -1000 m'};
X0_case = [0 1000 0 0; 0 -1000 0 0; 1000 0 0 0; -1000 0 0 0]';
for k = 1:4
    [en_case(k), hCase] = rendezvous_case(X0_case(:,k), Ea_t, C_T, C_t, D_t, t, T, ...
                                         sprintf('Case %d: %s', k, caseNames{k}));
    save_key_fig(hCase, sprintf('p1_optimal_case%d', k), SAVE_FIGURES, figDir);
end
[en_max, i_max] = max(en_case);
fprintf('Q4.3 - Largest energy consumption: case %d (%s), energy = %.4f\n', ...
        i_max, caseNames{i_max}, en_max);

fprintf('[elapsed %.0f s: open-loop cases]\n', toc(tStart));

%% Q3.6 - Optimal command in closed loop
% From the open-loop solution:
%   X(t) = e^(At) (X0 + C(t) psi0)  and  psi0 = -C(T)^-1 X0
%   =>  e^(-At) X(t) = (C(T) - C(t)) C(T)^-1 X0 = -(C(T) - C(t)) psi0
%   =>  psi0 = -(C(T) - C(t))^-1 e^(-At) X(t)
% With psi(t) = e^(-A't) psi0 and u = B' psi(t), the closed-loop command is
%   u(t) = -B' e^(-A't) (C(T) - C(t))^-1 e^(-At) X(t)
% The gain is time varying and becomes infinite at t = T (C(T) - C(T) = 0),
% so the closed-loop simulation is stopped slightly before T.
Cfun = matlabFunction(C_t, 'Vars', t);   % fast numerical evaluation of C(t)
B1 = [0; 0; 0; 1];                      % tangential thrust only
[hCl, hRev] = closed_loop_case([0; 1000; 0; 0], zeros(4, 1), A_num, B1, Cfun, C_T_num, T, ...
                               'Case 1, rendezvous at X(T) = 0');
save_key_fig(hCl, 'p1_closed_loop_case1', SAVE_FIGURES, figDir);
save_key_fig(hRev, 'p1_revenue_hamiltonian_case1', SAVE_FIGURES, figDir);

%% Annex question - Closed-loop optimal command ending at X1 = [0; -10; 0; 0]
% X1 is an equilibrium (A X1 = 0), so dX = X - X1 obeys the same equation
% dX' = A dX + B u. Applying the same law to dX gives
%   u(t) = -B' e^(-A't) (C(T) - C(t))^-1 e^(-At) (X(t) - X1)
% and the trajectory ends at X(T) = X1.
hAnnex = closed_loop_case([0; 1000; 0; 0], [0; -10; 0; 0], A_num, B1, Cfun, C_T_num, T, ...
                          'Case 1, rendezvous at X(T) = X1 (annex)');
save_key_fig(hAnnex, 'p1_closed_loop_to_X1', SAVE_FIGURES, figDir);

fprintf('[elapsed %.0f s: end of Part 1]\n', toc(tStart));

%% Part 2 - Relative position control around X1 = [0; -10; 0; 0]
% X1 is an equilibrium point (A*X1 = 0), so u1 = 0 and the variational
% model dX = X - X1 has the same A and B matrices.
A = [0 0 1 0;
     0 0 0 1;
     3*w^2 0 0 -2*w;
     0 0 2*w 0];
B = [0 0; 0 0; 1 0; 0 1];      % both thrusts: u = [phi_z; phi_x]
C = [1 0 0 0; 0 1 0 0];        % measured outputs: z and x
D = zeros(2);
G = ss(A, B, C, D);

% Equilibrium check: X1 is an equilibrium with u1 = 0 if A*X1 + B*u1 = 0
X1 = [0; -10; 0; 0];
u1 = [0; 0];
fprintf('A*X1 + B*u1 = [%g; %g; %g; %g]\n', A*X1 + B*u1);
fprintf('X1 is an equilibrium with u1 = [%g; %g] (any constant x with z = 0 and zero velocity is).\n', u1);

%% 2.1a - LQ state feedback
% J = 1/2 int (0.01 (x+10)^2 + 0.01 z^2 + u'u) dt
Q = diag([0.01 0.01 0 0]);
R = eye(2);

% Poles are not placed explicitly, but the LQ closed loop is guaranteed stable.
Kc = lqr(A, B, Q, R, 0);       % last argument: cross-weighting matrix N = 0
fprintf('\n2.1a - LQ gain Kc =\n'); fprintf('   %10.5f %10.5f %10.5f %10.5f\n', Kc');
fprintf('2.1a - LQ closed-loop dynamics (eig(A - B Kc)):\n');
damp(A - B*Kc)                 % closed-loop dynamics of the state feedback
BO = ss(A, B, Kc, 0);          % loop transfer broken at the plant input
marge_module = 1/norm(inv(eye(2) + BO), Inf);   % multivariable modulus margin = 1/||S||inf
fprintf('2.1a - LQ multivariable modulus margin = %.4f\n', marge_module);

% Single-loop stability margins
% Loop opened on z (x-channel closed)
BFx = feedback(BO, 1, 2, 2);   % feedback() applies the minus sign itself
report_margins(BFx(1,1), 'LQ, loop opened on z (x closed)');
% Loop opened on x (z-channel closed)
BFz = feedback(BO, 1, 1, 1);
report_margins(BFz(2,2), 'LQ, loop opened on x (z closed)');

%% 2.1b - LQG controller
% Only x and z are measured. Measurement noise PSD V = I2,
% state noise acting on the inputs with PSD 0.1 I2  ->  W = 0.1 B B'.
W = 0.1*B*B';
V = eye(2);

Kf = lqr(A', C', W, V, 0);     % steady-state Kalman gain by duality
Kf = Kf';
fprintf('\n2.1b - Kalman gain Kf =\n'); fprintf('   %10.5f %10.5f\n', Kf');
fprintf('2.1b - Estimator dynamics (eig(A - Kf C)):\n');
damp(A - Kf*C)                 % estimator dynamics

Klqg = ss(A - B*Kc - Kf*C + Kf*D*Kc, Kf, Kc, 0);
BF = feedback(G, Klqg);

% Separation principle: closed-loop poles = controller poles U estimator poles
fprintf('2.1b - LQG closed-loop poles:\n');
damp(BF)
p_cl  = eig(BF);
p_sep = [eig(A - B*Kc); eig(A - Kf*C)];
sep_err = max(arrayfun(@(p) min(abs(p - p_sep)), p_cl));
fprintf('2.1b - Separation principle: %d closed-loop poles, max distance to eig(A-BKc) U eig(A-KfC) = %.2e\n', ...
        numel(p_cl), sep_err);

% Open loop with the controller (broken at the plant input)
BOlqg = Klqg*G;

% Single-loop stability margins
BFx_lqg = feedback(BOlqg, 1, 2, 2);
report_margins(BFx_lqg(1,1), 'LQG, loop opened on z (x closed)');
BFz_lqg = feedback(BOlqg, 1, 1, 1);
report_margins(BFz_lqg(2,2), 'LQG, loop opened on x (z closed)');

% Multivariable modulus margin
mmodule = 1/norm(inv(eye(2) + BOlqg), Inf);
fprintf('2.1b - LQG multivariable modulus margin = %.4f\n', mmodule);

% Frequency response of the LQG controller
figure('Name', 'Bode K_LQG'); bode(Klqg); grid on;
title('Frequency response of K_{LQG}(s) (W = 0.1 I_2)');

%% 2.1c - LQG/LTR: increase the state noise W = 0.1 rho I2
% rho is increased (step 1) until both single-loop phase margins
% (z channel and x channel) exceed 45 deg.
rho = 1;
rho_step = 1;
rho_max = 1000;                % safety bound for the search
while true
    W1 = 0.1*rho*B*B';
    Kf1 = lqr(A', C', W1, V)';
    Klqg1 = ss(A - B*Kc - Kf1*C + Kf1*D*Kc, Kf1, Kc, 0);
    BOlqg1 = Klqg1*G;
    L_z = feedback(BOlqg1, 1, 2, 2);   % loop opened on z, x channel closed
    L_x = feedback(BOlqg1, 1, 1, 1);   % loop opened on x, z channel closed
    [~, Pm_z] = margin(L_z(1,1));
    [~, Pm_x] = margin(L_x(2,2));
    if (Pm_z > 45 && Pm_x > 45) || rho >= rho_max
        break;
    end
    rho = rho + rho_step;
end
fprintf('LQG/LTR: chosen rho = %g (phase margins: z channel %.1f deg, x channel %.1f deg)\n', ...
        rho, Pm_z, Pm_x);
if rho >= rho_max && ~(Pm_z > 45 && Pm_x > 45)
    warning('LTR search stopped at rho_max without reaching 45 deg on both channels.');
end
W1 = 0.1*rho*B*B';
Kf = lqr(A', C', W1, V);
Kf1 = Kf';
Klqg1 = ss(A - B*Kc - Kf1*C + Kf1*D*Kc, Kf1, Kc, 0);
BOlqg1 = Klqg1*G;
mmodule1 = 1/norm(inv(eye(2) + BOlqg1), Inf);
fprintf('2.1c - LQG/LTR multivariable modulus margin = %.4f\n', mmodule1);
fprintf('2.1c - LQG/LTR estimator dynamics (eig(A - Kf1 C)):\n');
damp(A - Kf1*C)

BFx_lqg1 = feedback(BOlqg1, 1, 2, 2);
report_margins(BFx_lqg1(1,1), sprintf('LQG/LTR (rho = %g), loop opened on z (x closed)', rho));
BFz_lqg1 = feedback(BOlqg1, 1, 1, 1);
report_margins(BFz_lqg1(2,2), sprintf('LQG/LTR (rho = %g), loop opened on x (z closed)', rho));

% Frequency response: LQG vs LQG/LTR
hLtr = figure('Name', 'Bode K_LQG vs K_LQG/LTR'); bode(Klqg, Klqg1); grid on;
legend('LQG', sprintf('LQG/LTR (\\rho = %g)', rho), 'Location', 'best');
title('Frequency response of K_{LQG}(s) and K_{LQG/LTR}(s)');
save_key_fig(hLtr, 'p2_bode_lqg_vs_ltr', SAVE_FIGURES, figDir);

% Optional check: does K_LQG/LTR satisfy the controller template Grl of
% Section 2.2 (|K(jw)| <= |Grl(jw)|, i.e. <= -6 dB and -40 dB/dec roll-off
% beyond wrl = 5 rad/s)? Klqg1 is a full 2x2 controller, so each element
% is compared with the template.
wrl_chk = 5;
Grl_chk = tf(wrl_chk^2/2, [1 1.4*wrl_chk wrl_chk^2]);
wgrid = logspace(-4, 3, 700);
magK = abs(freqresp(Klqg1, wgrid));            % 2 x 2 x N
magGrl = squeeze(abs(freqresp(Grl_chk, wgrid)));
hGrl = figure('Name', 'K_LQG/LTR vs Grl'); hold on;
for i = 1:2
    for j = 1:2
        mag_ij = squeeze(magK(i,j,:));
        excess_dB = max(20*log10(mag_ij(:)./magGrl(:)));
        if excess_dB > 0
            status = 'VIOLATED';
        else
            status = 'satisfied';
        end
        fprintf('K_LQG/LTR(%d,%d): max |K|/|Grl| = %+.1f dB -> template %s\n', i, j, excess_dB, status);
        if i == j, lstyle = '-'; else, lstyle = '--'; end
        if i == 1, lw = 3; else, lw = 1.2; end   % (2,2) and (2,1) overlap (1,1) and (1,2): drawn thinner on top
        semilogx(wgrid, 20*log10(mag_ij), lstyle, 'LineWidth', lw, ...
                 'DisplayName', sprintf('|K_{LQG/LTR}(%d,%d)|', i, j));
    end
end
semilogx(wgrid, 20*log10(magGrl), 'k--', 'LineWidth', 1.5, 'DisplayName', '|G_{rl}|');
set(gca, 'XScale', 'log'); grid on; legend('Location', 'best');
xlabel('\omega [rad/s]'); ylabel('Gain [dB]');
title('LQG/LTR controller vs controller template G_{rl}');
save_key_fig(hGrl, 'p2_ltr_vs_grl_template', SAVE_FIGURES, figDir);

%% 2.2 - Structured H-infinity synthesis (decoupled controller Kz, Kx)
% Frequency templates
% Gperf(s) = 1/(s^2 + 1.4*wperf*s + wperf^2)            (rejection functions)
% Grl(s)   = 1/(2*(1 + 1.4*s/wrl + (s/wrl)^2))          (controllers: <= -6 dB, -40 dB/dec roll-off)
wperf = 0.3;
Gperf = tf(1, [1 1.4*wperf wperf^2]);
wrl = 5;
Grl = tf(wrl^2/2, [1 1.4*wrl wrl^2]);

% Tunable controllers with relative degree 2: 1 zero and 3 poles (n = 1)
Kz = tunableTF('Kzs', 1, 3);
Kx = tunableTF('Kxs', 1, 3);
Kz.u = {'Kzi'};
Kx.u = {'Kxi'};
Kz.y = {'Kzo'};
Kx.y = {'Kxo'};

% Decoupled controller K = diag(Kz, Kx)
K = append(Kz, Kx);

% Standard problem: inputs [w; u], outputs [z_perf; y]
P = ss(A, [B B], [C; C], 0);
CL = lft(P, K);                % positive-feedback interconnection
CL.u = {'w_z', 'w_x'};
CL.y = {'z_z', 'z_x'};

% Tuning goals. Kz and Kx are appended to CL so that their I/O are
% available as channels for the controller templates.
Req1 = TuningGoal.Gain('w_z', 'z_z', Gperf);
Req2 = TuningGoal.Gain('w_x', 'z_x', Gperf);
Req3 = TuningGoal.Gain('Kzi', 'Kzo', Grl);
Req4 = TuningGoal.Gain('Kxi', 'Kxo', Grl);
Req1.Name = 'R1 w_z->z'; Req2.Name = 'R2 w_x->x'; Req3.Name = 'R3 Kz'; Req4.Name = 'R4 Kx';

[CLopt, fbest, gbest] = systune(blkdiag(CL, Kz, Kx), [], [Req1, Req2, Req3, Req4]);
% gbest = normalized value of each hard goal (<= 1: goal met)
fprintf(['\n2.2 - systune (wperf = %g, wrl = %g): normalized goals [w_z->z, w_x->x, Kz, Kx] = ' ...
         '[%.4f %.4f %.4f %.4f] (<= 1: template met)\n'], wperf, wrl, gbest);

% Check the templates
hGoal = figure('Name', 'H-inf tuning goals', 'Position', [100 100 1100 750]); viewGoal([Req1, Req2, Req3, Req4], CLopt);
save_key_fig(hGoal, 'p2_hinf_goals', SAVE_FIGURES, figDir);

%% 2.2 - Analysis of the H-infinity solution
Kxopt = zpk(CLopt.Block.Kxs);  % zeros and poles
Kzopt = zpk(CLopt.Block.Kzs);
Kopt = blkdiag(Kzopt, Kxopt);
fprintf('2.2 - Tuned controllers:\n');
Kzopt
Kxopt

% Stability margins. lft uses positive feedback, so the minus sign is
% added here to write the loop in the standard negative-feedback form.
BOhinf = -G*Kopt;

BFx_hinf = feedback(BOhinf, 1, 2, 2);   % feedback() already closes with a minus sign
report_margins(BFx_hinf(1,1), 'H-inf, loop opened on z (x closed)');
BFz_hinf = feedback(BOhinf, 1, 1, 1);
report_margins(BFz_hinf(2,2), 'H-inf, loop opened on x (z closed)');

% Multivariable modulus margin
marge_mod = 1/norm(inv(eye(2) - G*Kopt), inf);
fprintf('2.2 - H-inf multivariable modulus margin = %.4f\n', marge_mod);

% Relative importance of the cross couplings
BF = feedback(G, -Kopt);       % close all loops: Fl(P, K_inf) from w to y
fprintf('2.2 - Peak gains of Fl(P,K): w_z->z %.3f, w_x->x %.3f (template peak |Gperf| = %.3f)\n', ...
        norm(BF(1,1), Inf), norm(BF(2,2), Inf), norm(Gperf, Inf));
coupling_z_to_x = norm(BF(2,1), Inf);
coupling_x_to_z = norm(BF(1,2), Inf);
fprintf('2.2 - Cross couplings: w_z->x %.3f, w_x->z %.3f\n', coupling_z_to_x, coupling_x_to_z);

%% 2.2 - When the frequencies wperf and wrl get closer, the trade-off gets harder
% Sweep of wperf with wrl = 5 rad/s: gbest > 1 means that at least one
% template cannot be met.
wperf_list = [0.3 0.5 1 2 3 4];
for wp = wperf_list
    Gp = tf(1, [1 1.4*wp wp^2]);
    [~, ~, g_wp] = systune(blkdiag(CL, Kz, Kx), [], ...
        [TuningGoal.Gain('w_z', 'z_z', Gp), TuningGoal.Gain('w_x', 'z_x', Gp), Req3, Req4], ...
        systuneOptions('Display', 'off'));
    fprintf('2.2 - trade-off: wperf = %4.1f rad/s, wrl = %g rad/s -> normalized goals [%.3f %.3f %.3f %.3f], max %.3f\n', ...
            wp, wrl, g_wp, max(g_wp));
end

wperf = 4;                     % previously 0.3 rad/s
Gperf = tf(1, [1 1.4*wperf wperf^2]);
wrl = 5;
Grl = tf(wrl^2/2, [1 1.4*wrl wrl^2]);

Req1 = TuningGoal.Gain('w_z', 'z_z', Gperf);
Req2 = TuningGoal.Gain('w_x', 'z_x', Gperf);
Req3 = TuningGoal.Gain('Kzi', 'Kzo', Grl);
Req4 = TuningGoal.Gain('Kxi', 'Kxo', Grl);
Req1.Name = 'R1 w_z->z'; Req2.Name = 'R2 w_x->x'; Req3.Name = 'R3 Kz'; Req4.Name = 'R4 Kx';

[CLopt, fbest, gbest] = systune(blkdiag(CL, Kz, Kx), [], [Req1, Req2, Req3, Req4]);
fprintf('2.2 - systune (wperf = %g, wrl = %g): normalized goals [%.4f %.4f %.4f %.4f]\n', wperf, wrl, gbest);

hGoal4 = figure('Name', 'H-inf tuning goals, wperf = 4', 'Position', [100 100 1100 750]); viewGoal([Req1, Req2, Req3, Req4], CLopt);
save_key_fig(hGoal4, 'p2_hinf_goals_wperf4', SAVE_FIGURES, figDir);

%% 2.2 - Reducing the cross coupling with additional gain constraints
wperf = 0.3;
Gperf = tf(1, [1 1.4*wperf wperf^2]);
wrl = 5;
Grl = tf(wrl^2/2, [1 1.4*wrl wrl^2]);

Req1 = TuningGoal.Gain('w_z', 'z_z', Gperf);
Req2 = TuningGoal.Gain('w_x', 'z_x', Gperf);
Req3 = TuningGoal.Gain('Kzi', 'Kzo', Grl);
Req4 = TuningGoal.Gain('Kxi', 'Kxo', Grl);
Req1.Name = 'R1 w_z->z'; Req2.Name = 'R2 w_x->x'; Req3.Name = 'R3 Kz'; Req4.Name = 'R4 Kx';
Req5 = TuningGoal.Gain('w_z', 'z_x', 0.01);   % limit coupling w_z -> x
Req6 = TuningGoal.Gain('w_x', 'z_z', 0.01);   % limit coupling w_x -> z
Req5.Name = 'R5 w_z->x'; Req6.Name = 'R6 w_x->z';

[CLopt, fbest, gbest] = systune(blkdiag(CL, Kz, Kx), [], [Req1, Req2, Req3, Req4, Req5, Req6]);

Kxopt = zpk(CLopt.Block.Kxs);
Kzopt = zpk(CLopt.Block.Kzs);
Kopt = blkdiag(Kzopt, Kxopt);
fprintf(['2.2 - systune with coupling constraints: normalized goals [w_z->z, w_x->x, Kz, Kx, ' ...
         'w_z->x, w_x->z] = [%.4f %.4f %.4f %.4f %.4f %.4f]\n'], gbest);
fprintf('2.2 - Tuned controllers with coupling constraints:\n');
Kzopt
Kxopt

BF = feedback(G, -Kopt);
fprintf('2.2 - With coupling constraints, peak gains: w_z->z %.3f, w_x->x %.3f\n', ...
        norm(BF(1,1), Inf), norm(BF(2,2), Inf));
coupling_z_to_x = norm(BF(2,1), Inf);
coupling_x_to_z = norm(BF(1,2), Inf);
fprintf('2.2 - With coupling constraints, cross couplings: w_z->x %.4f, w_x->z %.4f\n', ...
        coupling_z_to_x, coupling_x_to_z);
BOhinf = -G*Kopt;
BFx_c = feedback(BOhinf, 1, 2, 2);
BFz_c = feedback(BOhinf, 1, 1, 1);
report_margins(BFx_c(1,1), 'H-inf with coupling goals, loop opened on z (x closed)', false);
report_margins(BFz_c(2,2), 'H-inf with coupling goals, loop opened on x (z closed)', false);
fprintf('2.2 - With coupling constraints, multivariable modulus margin = %.4f\n', ...
        1/norm(inv(eye(2) - G*Kopt), inf));
hGoalC = figure('Name', 'H-inf tuning goals with coupling constraints', 'Position', [100 100 1500 750]);
viewGoal([Req1, Req2, Req3, Req4, Req5, Req6], CLopt);
save_key_fig(hGoalC, 'p2_hinf_goals_coupling', SAVE_FIGURES, figDir);

fprintf('[elapsed %.0f s: end of H-infinity syntheses]\n', toc(tStart));

%% Part 3 - Docking (Section 2.3)
% Simulink model models/simu_docking.slx, rebuilt by build_docking_model.m:
% plant G (State-Space block, initial state X1) and the decoupled
% controller K_inf = diag(Kz, Kx) from the last systune run (with coupling
% constraints). Reference: x_c(t) = -10 + t/100 for t < 1000 s, then
% x_c = 0; z_c = 0. lft(P, K) uses positive feedback (u = K y), so with a
% reference the control law is u = K_inf (y - y_c).
% The model reads A, B, C, D, X1 and the controller coefficients below
% from the workspace of this script.
[Kz_num, Kz_den] = tfdata(tf(Kzopt), 'v');
[Kx_num, Kx_den] = tfdata(tf(Kxopt), 'v');
% The model only reads workspace variables, so it does not depend on the
% synthesis result: it is (re)built only if missing or if REBUILD_MODEL is
% set to true.
REBUILD_MODEL = false;
mdlFile = fullfile(projDir, 'models', 'simu_docking.slx');
if REBUILD_MODEL || ~exist(mdlFile, 'file')
    mdlFile = build_docking_model(fullfile(projDir, 'models'));
end
[~, mdlName] = fileparts(mdlFile);

% Keep the Simulink cache files (slprj, *.slxc) out of the project folder
cacheCfg = Simulink.fileGenControl('getConfig');
cacheDir = tempname; mkdir(cacheDir);
Simulink.fileGenControl('set', 'CacheFolder', cacheDir, 'CodeGenFolder', cacheDir);
load_system(mdlFile);
simOut = sim(mdlName, 'ReturnWorkspaceOutputs', 'on');
close_system(mdlName, 0);
Simulink.fileGenControl('setConfig', 'config', cacheCfg);
rmdir(cacheDir, 's');

% Simulink results resampled on a regular grid
t_dock = (0:0.5:1500)';                 % [s]
sl = @(name) resample_ts(simOut.get(name), t_dock);
x_sl    = sl('x_sim');
z_sl    = sl('z_sim');
phi_sl  = [sl('phiz_sim'), sl('phix_sim')];
xc_sl   = sl('xc_sim');

x_c = -10 + t_dock/100;                 % reference on x [m]
x_c(t_dock >= 1000) = 0;
fprintf('\n2.3 - Docking (Simulink, %s): max |x_c(Simulink) - x_c(analytic)| = %.2e m\n', ...
        mdlName, max(abs(xc_sl - x_c)));

% Cross-check: same closed loop in pure MATLAB (lsim), written in the
% variational coordinates dX = X - X1 (dx = x + 10), zero initial state.
Gd = G;
Gd.InputName = {'phi_z', 'phi_x'};
Gd.OutputName = {'z', 'dx'};
Kd = ss(Kopt);
Kd.InputName = {'ez', 'ex'};
Kd.OutputName = {'phi_z', 'phi_x'};
Sum_z = sumblk('ez = z - dzc');
Sum_x = sumblk('ex = dx - dxc');
CLdock = connect(Gd, Kd, Sum_z, Sum_x, {'dzc', 'dxc'}, {'z', 'dx', 'phi_z', 'phi_x'});
fprintf('2.3 - Docking closed loop with K_inf stable: %d\n', isstable(CLdock));

r_dock = [zeros(size(t_dock)), x_c + 10];   % [dz_c, dx_c]
Y_dock = lsim(CLdock, r_dock, t_dock);
z_dock = Y_dock(:,1);
x_dock = Y_dock(:,2) - 10;              % back to absolute x
phi_dock = Y_dock(:,3:4);
fprintf('2.3 - Simulink vs lsim, max difference: x %.2e m, z %.2e m, phi_z %.2e, phi_x %.2e\n', ...
        max(abs(x_sl - x_dock)), max(abs(z_sl - z_dock)), ...
        max(abs(phi_sl(:,1) - phi_dock(:,1))), max(abs(phi_sl(:,2) - phi_dock(:,2))));

[~, i1000] = min(abs(t_dock - 1000));
fprintf('2.3 - K_inf docking: x(1000 s) = %.4f m (x_c = 0), x(1500 s) = %.4f m, max |z| = %.3e m\n', ...
        x_sl(i1000), x_sl(end), max(abs(z_sl)));
ramp = t_dock > 200 & t_dock < 1000;    % ramp phase after the initial transient
fprintf(['2.3 - K_inf docking: max |x - x_c| = %.4f m (overall), %.4f m (200-1000 s), ' ...
         'max |phi_z| = %.3e, max |phi_x| = %.3e m/s^2\n'], ...
        max(abs(x_sl - x_c)), max(abs(x_sl(ramp) - x_c(ramp))), ...
        max(abs(phi_sl(:,1))), max(abs(phi_sl(:,2))));

% Same docking with the LQG/LTR controller (negative feedback, u = K (y_c - y))
Kl = Klqg1;
Kl.InputName = {'ez', 'ex'};
Kl.OutputName = {'phi_z', 'phi_x'};
CLdock_lqg = connect(Gd, Kl, sumblk('ez = dzc - z'), sumblk('ex = dxc - dx'), ...
                     {'dzc', 'dxc'}, {'z', 'dx', 'phi_z', 'phi_x'});
Y_lqg = lsim(CLdock_lqg, r_dock, t_dock);
x_lqg = Y_lqg(:,2) - 10;
fprintf(['2.3 - LQG/LTR docking: x(1000 s) = %.4f m, max |x - x_c| = %.4f m (overall), %.4f m (200-1000 s), ' ...
         'max |z| = %.3e m, max |phi_x| = %.3e m/s^2\n'], ...
        x_lqg(i1000), max(abs(x_lqg - x_c)), max(abs(x_lqg(ramp) - x_c(ramp))), ...
        max(abs(Y_lqg(:,1))), max(abs(Y_lqg(:,4))));

hDock = figure('Name', 'Docking', 'Position', [100 100 900 650]);
subplot(2,2,1);
cB = [0 0.447 0.741]; cR = [0.85 0.325 0.098];   % K_inf: blue, LQG/LTR: orange
plot(t_dock, x_c, 'k-', 'LineWidth', 3); hold on;
plot(t_dock, x_sl, '-', 'Color', cB, 'LineWidth', 1.5);
plot(t_dock, x_dock, '--', 'Color', [0.3 0.75 0.93], 'LineWidth', 1.5);
plot(t_dock, x_lqg, ':', 'Color', cR, 'LineWidth', 1.5); grid on;
xlabel('t [s]'); ylabel('x [m]');
legend('x_c', 'K_\infty (Simulink)', 'K_\infty (lsim)', 'LQG/LTR', 'Location', 'southeast');
title('Tangential position x');
subplot(2,2,2);
plot(t_dock, x_sl - x_c, 'Color', cB); hold on; plot(t_dock, x_lqg - x_c, 'Color', cR); grid on;
xlabel('t [s]'); ylabel('x - x_c [m]'); legend('K_\infty', 'LQG/LTR', 'Location', 'best');
title('Tracking error');
subplot(2,2,3);
plot(t_dock, z_sl, 'Color', cB); hold on; plot(t_dock, Y_lqg(:,1), 'Color', cR); grid on;
xlabel('t [s]'); ylabel('z [m]'); legend('K_\infty', 'LQG/LTR', 'Location', 'best');
title('Radial position z');
subplot(2,2,4);
plot(t_dock, phi_sl(:,1), '--', 'Color', cB); hold on;
plot(t_dock, phi_sl(:,2), 'Color', cB); plot(t_dock, Y_lqg(:,4), 'Color', cR); grid on;
ylim padded
xlabel('t [s]'); ylabel('Specific thrust [m/s^2]');
legend('\phi_z (K_\infty)', '\phi_x (K_\infty)', '\phi_x (LQG/LTR)', 'Location', 'best');
title('Commands');
sgtitle('Docking from x = -10 m to x = 0 m (Simulink model simu\_docking)');
save_key_fig(hDock, 'p2_docking', SAVE_FIGURES, figDir);

fprintf('[elapsed %.0f s: end of docking]\n', toc(tStart));

%% Local functions
function [en, hFig] = rendezvous_case(X_0, Ea_t, C_T, C_t, D_t, t, T, caseTitle)
% Optimal open-loop rendezvous from the initial state X_0: computes the
% initial adjoint vector, the optimal command and trajectory, prints and
% returns the consumed energy and plots the state, command and in-plane
% trajectories.
    P_0 = -C_T\X_0;                % Eq. (4): psi_0
    X_t = Ea_t*(X_0 + C_t*P_0);    % Eq. (3): optimal trajectory
    U_t = D_t'*P_0;                % Eq. (2): optimal open-loop command

    % Numerical evaluation of the trajectories (the symbolic expressions are
    % converted once to numerical functions instead of calling subs in the loop)
    Ninterval = 100;
    NPT = Ninterval + 1;           % number of samples
    trajt = (0:Ninterval)*T/Ninterval;
    trajX = zeros(4, NPT);
    % Exact symbolic evaluation, vectorized over the time samples (one subs
    % call per component instead of one per sample)
    for i = 1:4
        trajX(i,:) = double(subs(X_t(i), t, trajt));
    end
    traju = double(subs(U_t, t, trajt));

    % Cost (consumed energy)
    en = double(-0.5*P_0'*X_0);
    fprintf('%s, X0 = [%g; %g; %g; %g]: psi0 = [%.4e; %.4e; %.4e; %.4e], consumed energy = %.4f\n', ...
            caseTitle, X_0, double(P_0), en);
    fprintf('   X(T) = [%.1e; %.1e; %.1e; %.1e], max |u| = %.4e m/s^2\n', trajX(:,end), max(abs(traju)));

    % Plots (velocities scaled by 100 for readability)
    trajX(3,:) = trajX(3,:)*100.;
    trajX(4,:) = trajX(4,:)*100.;
    hFig = figure('Name', caseTitle, 'Position', [300 100 1000 600]);
    subplot(2,3,[1 2]); plot(trajt, trajX', 'LineWidth', 1.2); grid on; title('State trajectories');
    xlabel('t [s]'); ylabel('z, x [m];  100 dz/dt, 100 dx/dt [cm/s]'); xlim([0 T]);
    legend('z', 'x', '100 dz/dt', '100 dx/dt', 'Location', 'eastoutside');
    subplot(2,3,[4 5]); plot(trajt, traju, 'LineWidth', 1.2); grid on; title('Optimal open-loop command \phi_x(t)');
    xlabel('t [s]'); ylabel('\phi_x [m/s^2]'); xlim([0 T]);
    subplot(2,3,[3 6]); plot(trajX(1,:), trajX(2,:), 'b', 'LineWidth', 1.5); hold on;
    plot(trajX(1,1), trajX(2,1), 'go', 'MarkerFaceColor', 'g');
    plot(0, 0, 'rp', 'MarkerSize', 12, 'MarkerFaceColor', 'r');
    axis equal; grid on;
    legend('trajectory', 'start M(0)', 'station S', 'Location', 'southoutside');
    title('Trajectory in the orbital plane');
    xlabel('Radial z [m]'); ylabel('Tangential x [m]');
    sgtitle(sprintf('%s: energy C = %.4f', caseTitle, en));
end

function [hCl, hRev] = closed_loop_case(X_0, Xf, A, B, Cfun, C_T, T, caseTitle)
% Closed-loop optimal command (Q3.6) from X_0 to the final state Xf
% (Xf must be an equilibrium, A*Xf = 0), compared with the open-loop
% solution, and revenue R(t) / Hamiltonian H(t) along the trajectory (Q3.7).
%   A, B : numerical matrices (single input)
%   Cfun : handle returning C(t), C_T = C(T) (numerical)
    dX_0 = X_0 - Xf;

    % Open-loop solution (variational coordinates dX = X - Xf)
    P_0 = -C_T\dX_0;                              % psi0
    X_ol = @(tt) Xf + expm(A*tt)*(dX_0 + Cfun(tt)*P_0);
    psi = @(tt) expm(-A'*tt)*P_0;                 % adjoint vector psi(t)

    % Closed-loop law u(t, X) = -B' e^(-A't) (C(T) - C(t))^-1 e^(-At) (X - Xf)
    u_cl = @(tt, X) -B'*expm(-A'*tt)*((C_T - Cfun(tt))\(expm(-A*tt)*(X - Xf)));
    f_cl = @(tt, X) A*X + B*u_cl(tt, X);

    % The gain is infinite at t = T: C(T) - C(t) tends to a singular matrix
    % (and C(T) itself is badly scaled: entries from 1e3 to 1e9), so the
    % integration stops at 0.99 T and the expected near-singularity
    % warnings are silenced only while the closed-loop law is evaluated.
    t_end = 0.99*T;
    opts = odeset('RelTol', 1e-8, 'AbsTol', 1e-6);
    wState = warning('off', 'MATLAB:nearlySingularMatrix');
    wCleanup = onCleanup(@() warning(wState));
    [t_cl, X_cl] = ode45(f_cl, [0 t_end], X_0, opts);
    X_cl = X_cl';

    % Open-loop trajectory and commands on the same time grid
    n = numel(t_cl);
    X_ref = zeros(4, n);
    u_ref = zeros(1, n);
    u_fb  = zeros(1, n);
    for k = 1:n
        X_ref(:,k) = X_ol(t_cl(k));
        u_ref(k) = B'*psi(t_cl(k));
        u_fb(k)  = u_cl(t_cl(k), X_cl(:,k));
    end
    clear wCleanup                                % restore the warning state
    errX = max(abs(X_cl - X_ref), [], 2);
    fprintf('%s\n', caseTitle);
    fprintf('  Closed loop vs open loop, max |error| on [0, %.0f s]: z %.2e m, x %.2e m, zdot %.2e m/s, xdot %.2e m/s\n', ...
            t_end, errX);
    fprintf('  Max |u_closed - u_open| = %.2e\n', max(abs(u_fb - u_ref)));
    fprintf('  Closed-loop state at t = %.1f s: [%.4f; %.4f; %.2e; %.2e], target [%g; %g; %g; %g]\n', ...
            t_end, X_cl(:,end), Xf);

    hCl = figure('Name', ['Q3.6 - ' caseTitle]);
    subplot(2,2,1);
    plot(t_cl, X_ref(1,:), 'b', t_cl, X_cl(1,:), 'r--'); grid on;
    xlabel('t [s]'); ylabel('z [m]'); legend('open loop', 'closed loop', 'Location', 'best');
    title('Radial position z');
    subplot(2,2,2);
    plot(t_cl, X_ref(2,:), 'b', t_cl, X_cl(2,:), 'r--'); grid on;
    xlabel('t [s]'); ylabel('x [m]'); legend('open loop', 'closed loop', 'Location', 'best');
    title('Tangential position x');
    subplot(2,2,3);
    plot(t_cl, u_ref, 'b', t_cl, u_fb, 'r--'); grid on;
    xlabel('t [s]'); ylabel('\phi_x'); legend('open loop', 'closed loop', 'Location', 'best');
    title('Optimal command');
    subplot(2,2,4);
    plot(X_ref(1,:), X_ref(2,:), 'b', X_cl(1,:), X_cl(2,:), 'r--'); grid on;
    xlabel('z [m]'); ylabel('x [m]'); legend('open loop', 'closed loop', 'Location', 'best');
    title('Trajectory in the orbital plane');
    sgtitle(caseTitle);

    % Q3.7 - Revenue R(t) = int_t^T 1/2 u^2 dtau = -1/2 psi(t)' dX(t)
    % and Hamiltonian H = -1/2 u^2 + psi' (A dX + B u) along the optimal
    % trajectory. J = R(0) = -1/2 psi0' dX_0.
    tg = linspace(0, T, 1001);
    R_an = zeros(size(tg));
    H = zeros(size(tg));
    ug = zeros(size(tg));
    for k = 1:numel(tg)
        dX = X_ol(tg(k)) - Xf;
        ps = psi(tg(k));
        ug(k) = B'*ps;
        R_an(k) = -0.5*ps'*dX;
        H(k) = -0.5*ug(k)^2 + ps'*(A*dX + B*ug(k));
    end
    E_cum = cumtrapz(tg, 0.5*ug.^2);
    R_num = E_cum(end) - E_cum;                   % numerical int_t^T 1/2 u^2
    J = -0.5*P_0'*dX_0;
    fprintf('  Q3.7 - criterion J = -1/2 psi0''X0 = %.6f, R(0) = %.6f, numerical int_0^T u^2/2 = %.6f, R(T) = %.2e\n', ...
            J, R_an(1), R_num(1), R_an(end));
    fprintf('  Q3.7 - Hamiltonian: mean %.4e, max deviation from mean %.2e (constant for this autonomous problem)\n', ...
            mean(H), max(abs(H - mean(H))));

    hRev = figure('Name', ['Q3.7 - ' caseTitle]);
    subplot(2,1,1);
    plot(tg, R_an, 'b', tg, R_num, 'r--'); grid on;
    xlabel('t [s]'); ylabel('R(t)');
    legend('R(t) = -1/2 \psi(t)''X(t)', 'numerical \int_t^T u^2/2 d\tau', 'Location', 'best');
    title('Revenue R(t)');
    subplot(2,1,2);
    plot(tg, H); grid on;
    ylim(mean(H) + abs(mean(H))*[-0.5 0.5]);   % variations are at round-off level
    xlabel('t [s]'); ylabel('H(t)'); title('Hamiltonian along the optimal trajectory (constant)');
    sgtitle(caseTitle);
end

function save_key_fig(h, name, doSave, figDir)
% Exports a key figure as PNG (110 dpi) to figDir when doSave is true. Each
% figure is exported right after it is drawn.
    if ~doSave, return; end
    if ~exist(figDir, 'dir'), mkdir(figDir); end
    drawnow;
    exportgraphics(h, fullfile(figDir, [name '.png']), 'Resolution', 110);
    fprintf('Figure saved: %s.png\n', name);
end

function report_margins(L, label, doPlot)
% Prints all single-loop gain/phase/delay margins of the loop transfer L
% (negative-feedback convention) and, by default, plots its Bode diagram
% with the margins.
    if nargin < 3, doPlot = true; end
    S = allmargin(L);
    fprintf('%s:\n', label);
    if isempty(S.GainMargin)
        fprintf('   gain margins  [dB]   : none (infinite gain margin)\n');
    else
        fprintf('   gain margins  [dB]   : %s (at %s rad/s)\n', ...
                num2str(20*log10(S.GainMargin), '%.2f  '), num2str(S.GMFrequency, '%.4g  '));
    end
    fprintf('   phase margins [deg]  : %s (at %s rad/s)\n', ...
            num2str(S.PhaseMargin, '%.2f  '), num2str(S.PMFrequency, '%.4g  '));
    fprintf('   delay margin  [s]    : %s, closed loop stable: %d\n', ...
            num2str(S.DelayMargin, '%.4g  '), S.Stable);
    if doPlot
        figure('Name', label); margin(L); grid on; title(label);
    end
end

function y = resample_ts(ts, tq)
% Resamples a Simulink timeseries on the time grid tq (duplicate time
% stamps created by zero-crossing detection are removed first).
    [tu, iu] = unique(ts.Time, 'last');
    d = squeeze(ts.Data);
    y = interp1(tu, d(iu), tq);
end
