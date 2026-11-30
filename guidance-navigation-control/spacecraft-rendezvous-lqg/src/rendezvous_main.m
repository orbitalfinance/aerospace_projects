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
%                      (pure MATLAB with lsim, equivalent to the Simulink
%                      model asked in the assignment).
% Inputs  : none (all data defined in the script).
% Outputs : trajectory/command plots, consumed energy, maximum reachable
%           distance, closed-loop poles, stability margins, Bode plots,
%           tuning-goal plots.
% How to run: run this file (F5). Part 1 uses symbolic computation and
%           takes some time.
% Requires: Symbolic Math Toolbox, Control System Toolbox.

clear; close all; clc;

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

%% Optimal open-loop trajectories for the 4 initial conditions
en_case = zeros(1, 4);         % consumed energy of each case
% Case 1: x(0) = 1000 m
en_case(1) = rendezvous_case([0; 1000; 0; 0], Ea_t, C_T, C_t, D_t, t, T, [-1000 500 -2000 2000], 400);
% Case 2: x(0) = -1000 m
en_case(2) = rendezvous_case([0; -1000; 0; 0], Ea_t, C_T, C_t, D_t, t, T, [-500 1500 -2500 1500], 1300);
% Case 3: z(0) = 1000 m
en_case(3) = rendezvous_case([1000; 0; 0; 0], Ea_t, C_T, C_t, D_t, t, T, [-1000 1500 -1000 2500], 1300);
% Case 4: z(0) = -1000 m
en_case(4) = rendezvous_case([-1000; 0; 0; 0], Ea_t, C_T, C_t, D_t, t, T, [-1000 1000 -2500 1500], 1300);

caseNames = {'x(0) = 1000 m', 'x(0) = -1000 m', 'z(0) = 1000 m', 'z(0) = -1000 m'};
[en_max, i_max] = max(en_case);
fprintf('Q4.3 - Largest energy consumption: case %d (%s), energy = %.4f\n', ...
        i_max, caseNames{i_max}, en_max);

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
closed_loop_case([0; 1000; 0; 0], zeros(4, 1), A_num, B1, Cfun, C_T_num, T, ...
                 'Case 1, rendezvous at X(T) = 0');

%% Annex question - Closed-loop optimal command ending at X1 = [0; -10; 0; 0]
% X1 is an equilibrium (A X1 = 0), so dX = X - X1 obeys the same equation
% dX' = A dX + B u. Applying the same law to dX gives
%   u(t) = -B' e^(-A't) (C(T) - C(t))^-1 e^(-At) (X(t) - X1)
% and the trajectory ends at X(T) = X1.
closed_loop_case([0; 1000; 0; 0], [0; -10; 0; 0], A_num, B1, Cfun, C_T_num, T, ...
                 'Case 1, rendezvous at X(T) = X1 (annex)');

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
damp(A - B*Kc)                 % closed-loop dynamics of the state feedback
BO = ss(A, B, Kc, 0);          % loop transfer broken at the plant input
marge_module = 1/norm(inv(eye(2) + BO), Inf)   % multivariable modulus margin = 1/||S||inf

% Single-loop stability margins
% Loop opened on z (x-channel closed)
BFx = feedback(BO, 1, 2, 2);   % feedback() applies the minus sign itself
allmargin(BFx(1,1))            % margins on the z channel
figure; margin(BFx(1,1)); grid on;

% Loop opened on x (z-channel closed)
BFz = feedback(BO, 1, 1, 1);
allmargin(BFz(2,2))            % margins on the x channel
figure; margin(BFz(2,2)); grid on;

%% 2.1b - LQG controller
% Only x and z are measured. Measurement noise PSD V = I2,
% state noise acting on the inputs with PSD 0.1 I2  ->  W = 0.1 B B'.
W = 0.1*B*B';
V = eye(2);

Kf = lqr(A', C', W, V, 0);     % steady-state Kalman gain by duality
Kf = Kf';
damp(A - Kf*C)                 % estimator dynamics

Klqg = ss(A - B*Kc - Kf*C + Kf*D*Kc, Kf, Kc, 0);
BF = feedback(G, Klqg);

% Separation principle: closed-loop poles = controller poles U estimator poles
damp(BF)
damp(A - B*Kc)
damp(A - Kf*C)

% Open loop with the controller (broken at the plant input)
BOlqg = Klqg*G;

% Single-loop stability margins
BFx_lqg = feedback(BOlqg, 1, 2, 2);
allmargin(BFx_lqg(1,1))
figure; margin(BFx_lqg(1,1)); grid on;

BFz_lqg = feedback(BOlqg, 1, 1, 1);
allmargin(BFz_lqg(2,2))
figure; margin(BFz_lqg(2,2)); grid on;

% Multivariable modulus margin
mmodule = 1/norm(inv(eye(2) + BOlqg), Inf)

% Frequency response of the LQG controller
figure; bode(Klqg); grid on;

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
mmodule1 = 1/norm(inv(eye(2) + BOlqg1), Inf)

BFx_lqg1 = feedback(BOlqg1, 1, 2, 2);
allmargin(BFx_lqg1(1,1))
BFz_lqg1 = feedback(BOlqg1, 1, 1, 1);
allmargin(BFz_lqg1(2,2))
figure; margin(BFz_lqg1(2,2)); grid on;

% Frequency response: LQG vs LQG/LTR
figure; bode(Klqg, Klqg1); grid on;
legend('LQG', sprintf('LQG/LTR (\\rho = %g)', rho));

% Optional check: does K_LQG/LTR satisfy the controller template Grl of
% Section 2.2 (|K(jw)| <= |Grl(jw)|, i.e. <= -6 dB and -40 dB/dec roll-off
% beyond wrl = 5 rad/s)? Klqg1 is a full 2x2 controller, so each element
% is compared with the template.
wrl_chk = 5;
Grl_chk = tf(wrl_chk^2/2, [1 1.4*wrl_chk wrl_chk^2]);
wgrid = logspace(-4, 3, 700);
magK = abs(freqresp(Klqg1, wgrid));            % 2 x 2 x N
magGrl = squeeze(abs(freqresp(Grl_chk, wgrid)));
figure; hold on;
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
        semilogx(wgrid, 20*log10(mag_ij), 'DisplayName', sprintf('|K_{LQG/LTR}(%d,%d)|', i, j));
    end
end
semilogx(wgrid, 20*log10(magGrl), 'k--', 'LineWidth', 1.5, 'DisplayName', '|G_{rl}|');
set(gca, 'XScale', 'log'); grid on; legend('Location', 'best');
xlabel('\omega [rad/s]'); ylabel('Gain [dB]');
title('LQG/LTR controller vs controller template G_{rl}');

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

[CLopt, fbest, gbest] = systune(blkdiag(CL, Kz, Kx), [], [Req1, Req2, Req3, Req4]);

% Check the templates
figure; viewGoal([Req1, Req2, Req3, Req4], CLopt);

%% 2.2 - Analysis of the H-infinity solution
Kxopt = zpk(CLopt.Block.Kxs);  % zeros and poles
Kzopt = zpk(CLopt.Block.Kzs);
Kopt = blkdiag(Kzopt, Kxopt);

% Stability margins. lft uses positive feedback, so the minus sign is
% added here to write the loop in the standard negative-feedback form.
BOhinf = -G*Kopt;

BFx_hinf = feedback(BOhinf, 1, 2, 2);   % feedback() already closes with a minus sign
allmargin(BFx_hinf(1,1))
figure; margin(BFx_hinf(1,1)); grid on;

BFz_hinf = feedback(BOhinf, 1, 1, 1);
allmargin(BFz_hinf(2,2))
figure; margin(BFz_hinf(2,2)); grid on;

% Multivariable modulus margin
marge_mod = 1/norm(inv(eye(2) - G*Kopt), inf)

% Relative importance of the cross couplings
BF = feedback(G, -Kopt)        % close all loops
coupling_z_to_x = norm(BF(2,1), Inf)
coupling_x_to_z = norm(BF(1,2), Inf)

%% 2.2 - When the frequencies wperf and wrl get closer, the trade-off gets harder
wperf = 4;                     % previously 0.3 rad/s
Gperf = tf(1, [1 1.4*wperf wperf^2]);
wrl = 5;
Grl = tf(wrl^2/2, [1 1.4*wrl wrl^2]);

Req1 = TuningGoal.Gain('w_z', 'z_z', Gperf);
Req2 = TuningGoal.Gain('w_x', 'z_x', Gperf);
Req3 = TuningGoal.Gain('Kzi', 'Kzo', Grl);
Req4 = TuningGoal.Gain('Kxi', 'Kxo', Grl);

[CLopt, fbest, gbest] = systune(blkdiag(CL, Kz, Kx), [], [Req1, Req2, Req3, Req4]);

figure; viewGoal([Req1, Req2, Req3, Req4], CLopt);

%% 2.2 - Reducing the cross coupling with additional gain constraints
wperf = 0.3;
Gperf = tf(1, [1 1.4*wperf wperf^2]);
wrl = 5;
Grl = tf(wrl^2/2, [1 1.4*wrl wrl^2]);

Req1 = TuningGoal.Gain('w_z', 'z_z', Gperf);
Req2 = TuningGoal.Gain('w_x', 'z_x', Gperf);
Req3 = TuningGoal.Gain('Kzi', 'Kzo', Grl);
Req4 = TuningGoal.Gain('Kxi', 'Kxo', Grl);
Req5 = TuningGoal.Gain('w_z', 'z_x', 0.01);   % limit coupling w_z -> x
Req6 = TuningGoal.Gain('w_x', 'z_z', 0.01);   % limit coupling w_x -> z

[CLopt, fbest, gbest] = systune(blkdiag(CL, Kz, Kx), [], [Req1, Req2, Req3, Req4, Req5, Req6]);

Kxopt = zpk(CLopt.Block.Kxs);
Kzopt = zpk(CLopt.Block.Kzs);
Kopt = blkdiag(Kzopt, Kxopt);

BF = feedback(G, -Kopt)
coupling_z_to_x = norm(BF(2,1), Inf)
coupling_x_to_z = norm(BF(1,2), Inf)
figure; viewGoal([Req1, Req2, Req3, Req4, Req5, Req6], CLopt);

%% Part 3 - Docking (Section 2.3)
% The assignment asks for a Simulink model. The models used at the time
% (simu_Docking_Hinf.slx, simu_Docking_LQG.slx) are not available, so the
% same closed loop is simulated here in MATLAB with lsim: plant G and the
% decoupled controller K_inf = diag(Kz, Kx) from the last systune run
% (with coupling constraints).
% Reference: x_c(t) = -10 + t/100 for t < 1000 s, then x_c = 0; z_c = 0.
% lft(P, K) uses positive feedback (u = K y), so with a reference the
% control law is u = K_inf (y - y_c). The simulation is written in the
% variational coordinates dX = X - X1 (dx = x + 10), starting at X1 with
% zero controller states.
Gd = G;
Gd.InputName = {'phi_z', 'phi_x'};
Gd.OutputName = {'z', 'dx'};
Kd = ss(Kopt);
Kd.InputName = {'ez', 'ex'};
Kd.OutputName = {'phi_z', 'phi_x'};
Sum_z = sumblk('ez = z - dzc');
Sum_x = sumblk('ex = dx - dxc');
CLdock = connect(Gd, Kd, Sum_z, Sum_x, {'dzc', 'dxc'}, {'z', 'dx', 'phi_z', 'phi_x'});
fprintf('Docking closed loop stable: %d\n', isstable(CLdock));

t_dock = (0:0.5:1500)';                 % [s]
x_c = -10 + t_dock/100;                 % reference on x [m]
x_c(t_dock >= 1000) = 0;
r_dock = [zeros(size(t_dock)), x_c + 10];   % [dz_c, dx_c]
Y_dock = lsim(CLdock, r_dock, t_dock);
z_dock = Y_dock(:,1);
x_dock = Y_dock(:,2) - 10;              % back to absolute x
phi_dock = Y_dock(:,3:4);

[~, i1000] = min(abs(t_dock - 1000));
fprintf('Docking: x(1000 s) = %.4f m (x_c = 0), x(1500 s) = %.4f m, max |z| = %.3e m\n', ...
        x_dock(i1000), x_dock(end), max(abs(z_dock)));
fprintf('Docking: max tracking error |x - x_c| = %.4f m, max |phi_z| = %.3e, max |phi_x| = %.3e\n', ...
        max(abs(x_dock - x_c)), max(abs(phi_dock(:,1))), max(abs(phi_dock(:,2))));

figure('Name', 'Docking with K_inf');
subplot(3,1,1);
plot(t_dock, x_c, 'k--', t_dock, x_dock, 'b'); grid on;
xlabel('t [s]'); ylabel('x [m]'); legend('x_c', 'x', 'Location', 'best');
title('Docking: tangential position');
subplot(3,1,2);
plot(t_dock, z_dock); grid on;
xlabel('t [s]'); ylabel('z [m]'); title('Docking: radial position');
subplot(3,1,3);
plot(t_dock, phi_dock); grid on;
xlabel('t [s]'); ylabel('Specific thrust'); legend('\phi_z', '\phi_x', 'Location', 'best');
title('Docking: commands');

%% Local functions
function en = rendezvous_case(X_0, Ea_t, C_T, C_t, D_t, t, T, axLim, zArrow)
% Optimal open-loop rendezvous from the initial state X_0: computes the
% initial adjoint vector, the optimal command and trajectory, prints and
% returns the consumed energy and plots the state, command and in-plane
% trajectories.
    P_0 = -C_T\X_0;                % Eq. (4): psi_0
    X_t = Ea_t*(X_0 + C_t*P_0);    % Eq. (3): optimal trajectory
    U_t = D_t'*P_0;                % Eq. (2): optimal open-loop command

    % Numerical evaluation of the trajectories
    Ninterval = 100;
    NPT = Ninterval + 1;           % number of samples
    trajX = zeros(4, NPT);
    traju = zeros(1, NPT);
    trajt = zeros(1, NPT);
    for k = 1:NPT
        t_num = (k-1)*T/Ninterval;
        trajt(k) = t_num;
        traju(k) = double(subs(U_t, t, t_num));
        trajX(:,k) = double(subs(X_t, t, t_num));
    end

    % Cost (consumed energy)
    en = double(-0.5*P_0'*X_0);
    fprintf('X0 = [%g; %g; %g; %g]: consumed energy = %.4f\n', X_0, en);

    % Plots (velocities scaled by 100 for readability)
    trajX(3,:) = trajX(3,:)*100.;
    trajX(4,:) = trajX(4,:)*100.;
    figure('Position', [300 100 640 600], ...
           'PaperType', 'a4', ...
           'PaperUnits', 'centimeters', ...
           'PaperPosition', [2 2 17 22]);
    subplot(2,2,1); plot(trajt, trajX'); grid on; title('State trajectories');
    xlabel('t [s]'); legend('z', 'x', '100 dz/dt', '100 dx/dt', 'Location', 'best');
    subplot(2,2,2); plot(trajt, traju); grid on; title('Command trajectory \phi_x');
    xlabel('t [s]');
    subplot(2,2,4); plot(trajX(1,:), trajX(2,:)); axis(axLim); hold on;
    plot([0 zArrow], [0 0]); plot(zArrow, 0, '>'); text(zArrow + 100, 0, 'Z');
    plot([0 0], [0 1000]); plot(0, 1000, '^'); text(0, 1300, 'X');
    title('Trajectory in the orbital plane');
    xlabel('Radial displacement z [m]'); ylabel('Tangential displacement x [m]'); grid on;
    subplot(2,2,3); axis off;
    title(sprintf('X0 = [%g; %g; %g; %g]', X_0));
end

function closed_loop_case(X_0, Xf, A, B, Cfun, C_T, T, caseTitle)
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

    % The gain is infinite at t = T: C(T) - C(t) tends to a singular matrix,
    % so the integration stops at 0.99 T and the expected near-singularity
    % warnings are silenced only inside this integration.
    t_end = 0.99*T;
    opts = odeset('RelTol', 1e-8, 'AbsTol', 1e-6);
    wState = warning('off', 'MATLAB:nearlySingularMatrix');
    wCleanup = onCleanup(@() warning(wState));
    [t_cl, X_cl] = ode45(f_cl, [0 t_end], X_0, opts);
    clear wCleanup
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
    errX = max(abs(X_cl - X_ref), [], 2);
    fprintf('%s\n', caseTitle);
    fprintf('  Closed loop vs open loop, max |error| on [0, %.0f s]: z %.2e m, x %.2e m, zdot %.2e m/s, xdot %.2e m/s\n', ...
            t_end, errX);
    fprintf('  Max |u_closed - u_open| = %.2e\n', max(abs(u_fb - u_ref)));
    fprintf('  Closed-loop state at t = %.1f s: [%.4f; %.4f; %.2e; %.2e], target [%g; %g; %g; %g]\n', ...
            t_end, X_cl(:,end), Xf);

    figure('Name', ['Q3.6 - ' caseTitle]);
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

    figure('Name', ['Q3.7 - ' caseTitle]);
    subplot(2,1,1);
    plot(tg, R_an, 'b', tg, R_num, 'r--'); grid on;
    xlabel('t [s]'); ylabel('R(t)');
    legend('R(t) = -1/2 \psi(t)''X(t)', 'numerical \int_t^T u^2/2 d\tau', 'Location', 'best');
    title('Revenue R(t)');
    subplot(2,1,2);
    plot(tg, H); grid on;
    xlabel('t [s]'); ylabel('H(t)'); title('Hamiltonian along the optimal trajectory');
    sgtitle(caseTitle);
end
