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
%             Part 3 - Docking simulation (requires Simulink models that
%                      are not included, see the end of the script).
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
% Case 1: x(0) = 1000 m
rendezvous_case([0; 1000; 0; 0], Ea_t, C_T, C_t, D_t, t, T, [-1000 500 -2000 2000], 400);
% Case 2: x(0) = -1000 m
rendezvous_case([0; -1000; 0; 0], Ea_t, C_T, C_t, D_t, t, T, [-500 1500 -2500 1500], 1300);
% Case 3: z(0) = 1000 m
rendezvous_case([1000; 0; 0; 0], Ea_t, C_T, C_t, D_t, t, T, [-1000 1500 -1000 2500], 1300);
% Case 4: z(0) = -1000 m
rendezvous_case([-1000; 0; 0; 0], Ea_t, C_T, C_t, D_t, t, T, [-1000 1000 -2500 1500], 1300);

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

%% 2.1a - LQ state feedback
% J = 1/2 int (0.01 (x+10)^2 + 0.01 z^2 + u'u) dt
Q = diag([0.01 0.01 0 0]);
R = eye(2);

% Poles are not placed explicitly, but the LQ closed loop is guaranteed stable.
Kc = lqr(A, B, Q, R, 0);       % last argument: cross-weighting matrix N = 0
damp(A - B*Kc)                 % closed-loop dynamics of the state feedback
BO = ss(A, B, Kc, 0);          % loop transfer broken at the plant input
marge_module = 1/hinfnorm(inv(eye(2) + BO))   % multivariable modulus margin = 1/||S||inf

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
mmodule = 1/hinfnorm(inv(eye(2) + BOlqg))

% Frequency response of the LQG controller
figure; bode(Klqg); grid on;

%% 2.1c - LQG/LTR: increase the state noise W = 0.1 rho I2
% rho is increased until both phase margins exceed 45 deg.
rho = 26;
W1 = 0.1*rho*B*B';
Kf = lqr(A', C', W1, V);
Kf1 = Kf';
Klqg1 = ss(A - B*Kc - Kf1*C + Kf1*D*Kc, Kf1, Kc, 0);
BOlqg1 = Klqg1*G;
mmodule1 = 1/hinfnorm(inv(eye(2) + BOlqg1))

BFx_lqg1 = feedback(BOlqg1, 1, 2, 2);
allmargin(BFx_lqg1(1,1))
BFz_lqg1 = feedback(BOlqg1, 1, 1, 1);
allmargin(BFz_lqg1(2,2))
figure; margin(BFz_lqg1(2,2)); grid on;

% Frequency response: LQG vs LQG/LTR
figure; bode(Klqg, Klqg1); grid on;
legend('LQG', sprintf('LQG/LTR (\\rho = %g)', rho));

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
coupling_z_to_x = hinfnorm(BF(2,1))
coupling_x_to_z = hinfnorm(BF(1,2))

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
coupling_z_to_x = hinfnorm(BF(2,1))
coupling_x_to_z = hinfnorm(BF(1,2))
figure; viewGoal([Req1, Req2, Req3, Req4, Req5, Req6], CLopt);

%% Part 3 - Docking (Simulink models not included in this repository)
% The docking simulations (x_c(t) = -10 + t/100 over 1000 s) used the
% Simulink models simu_Docking_Hinf.slx and simu_Docking_LQG.slx, which
% are not available. They are only run if found on the path.
x0 = -10;                      % initial x position [m] (H-infinity model)
x0hat = -10;                   % initial estimated x position [m] (LQG model)
if exist('simu_Docking_Hinf', 'file')
    run simu_Docking_Hinf
else
    warning('simu_Docking_Hinf not found: H-infinity docking simulation skipped.');
end
if exist('simu_Docking_LQG', 'file')
    run simu_Docking_LQG
else
    warning('simu_Docking_LQG not found: LQG docking simulation skipped.');
end

%% Local functions
function rendezvous_case(X_0, Ea_t, C_T, C_t, D_t, t, T, axLim, zArrow)
% Optimal open-loop rendezvous from the initial state X_0: computes the
% initial adjoint vector, the optimal command and trajectory, prints the
% consumed energy and plots the state, command and in-plane trajectories.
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
