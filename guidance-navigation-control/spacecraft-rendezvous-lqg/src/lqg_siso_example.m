%% LQG_SISO_EXAMPLE - LQG controller on a 3-state SISO example
%
% Purpose : Build an LQG controller from a given LQ gain Kc and Kalman gain
%           Kf, check the separation principle and compute the stability
%           margins (warm-up exercise before the rendezvous project).
% Inputs  : data/problemeLQG.mat (provided by the course), containing
%             G  - plant (ss, 3 states, 1 input, 1 output)
%             Kc - LQ state-feedback gain (1x3)
%             Kf - Kalman gain, stored as a row vector (1x3)
% Outputs : estimator and closed-loop poles, margins, modulus margin,
%           Bode plot of the controller.
% How to run: run this file (F5). The data file is located automatically.
% Requires: Control System Toolbox.

clear; close all; clc;

rootDir = fileparts(fileparts(mfilename('fullpath')));
load(fullfile(rootDir, 'data', 'problemeLQG.mat'), 'G', 'Kc', 'Kf');

A = G.A;
B = G.B;
C = G.C;
D = G.D;
Kf = Kf';                      % column vector (3x1)

damp(A - Kf*C)                 % estimator dynamics

Klqg = ss(A - B*Kc - Kf*C + Kf*D*Kc, Kf, Kc, 0);
BF = feedback(G, Klqg);

% Separation principle: closed-loop poles = controller poles U estimator poles
damp(BF)
damp(A - B*Kc)
damp(A - Kf*C)

% Open loop with the controller (broken at the plant input)
BOlqg = Klqg*G;
allmargin(BOlqg)

% Modulus margin
mmodule = 1/norm(inv(1 + BOlqg), Inf)

% Frequency response of the controller
figure; bode(Klqg); grid on;
