%% LQG_HINF_TRAINING - Practice script: LQR, LQG and structured H-infinity
%
% Purpose : Preliminary practice runs before the final version in
%           rendezvous_main.m.
%             1. LQR on a 2-state toy system (unstable plant with poles at +1 and -1,
%                A = [0 1; 1 0]) with output weighting Q = C'C.
%             2. LQ/LQG on the rendezvous (Clohessy-Wiltshire) model with
%                identity weights and W = 0.01 B B'.
%             3. Structured H-infinity synthesis with systune (first
%                choice of templates).
% Inputs  : none.
% Outputs : closed-loop poles, stability margins, Bode plots, tuning goals.
% How to run: run this file (F5). Independent of the other scripts.
% Requires: Control System Toolbox.

clear; close all; clc;

%% 1. LQR on a 2-state toy system
C = [5 1];
Q = C'*C                       % weight on the output y = C x
A = [0 1;
     1 0];
B = [0; 1];

Kc = lqr(A, B, Q, 0.0001, 0);  % R = 1e-4 (cheap control), N = 0 (no cross term)
damp(A - B*Kc)                 % closed loop is stable
BO = ss(A, B, Kc, 0);          % loop transfer broken at the plant input
allmargin(BO)

%% 2. LQ / LQG on the rendezvous model
Torb = 5400.;                  % orbital period [s] (given)
w = 2*pi/Torb;                 % orbital rate [rad/s]

Q = eye(4);
R = eye(2);

A = [0 0 1 0;
     0 0 0 1;
     3*w^2 0 0 -2*w;
     0 0 2*w 0];
C = [1 0 0 0; 0 1 0 0];        % measured outputs: z and x
B = [0 0; 0 0; 1 0; 0 1];      % inputs: phi_z, phi_x
D = zeros(2);

% Poles are not placed explicitly, but the LQ closed loop is guaranteed stable.
Kc = lqr(A, B, Q, R, 0);       % last argument: cross-weighting matrix N = 0
damp(A - B*Kc)
BO = ss(A, B, Kc, 0);
marge_module = 1/norm(inv(eye(2) + BO), Inf)   % multivariable modulus margin = 1/||S||inf

% Single-loop margins: loop opened on z (x-channel closed)
BFx = feedback(BO, 1, 2, 2);   % feedback() applies the minus sign itself
allmargin(BFx(1,1))
figure; margin(BFx(1,1)); grid on;

% Loop opened on x (z-channel closed)
BFz = feedback(BO, 1, 1, 1);
allmargin(BFz(2,2))
figure; margin(BFz(2,2)); grid on;

% Noise power spectral densities
W = 0.01*B*B';
V = eye(2);

Kf = lqr(A', C', W, V, 0);     % steady-state Kalman gain by duality
Kf = Kf';
damp(A - Kf*C)                 % estimator dynamics

Klqg = ss(A - B*Kc - Kf*C + Kf*D*Kc, Kf, Kc, 0);
G = ss(A, B, C, D);
BF = feedback(G, Klqg);

% Separation principle check
damp(BF)
damp(A - B*Kc)
damp(A - Kf*C)

% Open loop with the controller
BOlqg = Klqg*G;

BFx_lqg = feedback(BOlqg, 1, 2, 2);
allmargin(BFx_lqg(1,1))
figure; margin(BFx_lqg(1,1)); grid on;

BFz_lqg = feedback(BOlqg, 1, 1, 1);
allmargin(BFz_lqg(2,2))
figure; margin(BFz_lqg(2,2)); grid on;

mmodule = 1/norm(inv(eye(2) + BOlqg), Inf)

figure; bode(Klqg); grid on;

%% 3. Structured H-infinity synthesis
% Frequency templates
wperf = 0.3;
Gperf = tf([1, 0], [1 1.4*wperf 1*wperf^2])*tf(1, [1 wperf]);
Grl = tf(10, [1 0]);

% Tunable controllers (2 zeros, 3 poles)
Kz = tunableTF('Kzs', 2, 3);
Kx = tunableTF('Kxs', 2, 3);
Kz.u = {'Kzi'};
Kx.u = {'Kxi'};
Kz.y = {'Kzo'};
Kx.y = {'Kxo'};

% Decoupled controller K = diag(Kz, Kx)
K = append(Kz, Kx);

P = ss(A, [B B], [C; C], 0);
CL = lft(P, K);
CL.u = {'w_z', 'w_x'};
CL.y = {'z_z', 'z_x'};

% Tuning goals on the rejection functions and on the controllers
Req1 = TuningGoal.Gain('w_z', 'z_z', Gperf);
Req2 = TuningGoal.Gain('w_x', 'z_x', Gperf);
Req3 = TuningGoal.Gain('Kzi', 'Kzo', Grl);
Req4 = TuningGoal.Gain('Kxi', 'Kxo', Grl);

[CLopt, fbest, gbest] = systune(blkdiag(CL, Kz, Kx), [], [Req1, Req2, Req3, Req4]);

figure; viewGoal([Req1, Req2, Req3, Req4], CLopt);

Kxopt = zpk(CLopt.Block.Kxs);  % zeros and poles
Kzopt = zpk(CLopt.Block.Kzs);
Kopt = blkdiag(Kzopt, Kxopt);
gbest
