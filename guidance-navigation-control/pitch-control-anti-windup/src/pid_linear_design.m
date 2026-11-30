%% PID_LINEAR_DESIGN - Linear PID pitch-attitude controller (Part 1, Q1.1-1.2)
%
% Purpose : Check that the PID-type controller C(s) = 0.8 (1+s)^2 / s
%           stabilises the unstable pitch dynamics Sigma(s) with acceptable
%           margins, and simulate the closed-loop step response of the
%           standard unity-feedback structure (Simulink model schema2.slx).
% Inputs  : models/schema2.slx (uses the workspace variable tau)
% Outputs : Bode plot with gain/phase margins, closed-loop poles (damp),
%           closed-loop step response, state-space realisation of the
%           single-input / two-output plant [theta; q] used in sys1..sys5.
% How to run: open MATLAB in any folder and run this file (F5). The models
%           folder is added to the path automatically.
% Requires: Control System Toolbox, Simulink.

clear; close all; clc;

rootDir = fileparts(fileparts(mfilename('fullpath')));
addpath(fullfile(rootDir, 'models'));

tau = 0.1;   % actuator time constant [s] (read by schema2.slx)

%% Q1.1 - Open-loop analysis of L(s) = C(s) Sigma(s)
% Sigma(s) = actuator 1/(1+0.1s) times pitch dynamics 5/(s^2-1)
Sigma = 5*tf(1, [0.1 1 -0.1 -1])
C     = 0.8*tf([1 2 1], [1 0])          % 0.8 (1+s)^2 / s

figure;
margin(C*Sigma); grid on;               % gain and phase margins

BF = feedback(C*Sigma, 1)               % closed loop theta/theta_c
damp(BF)                                % closed-loop poles, damping, natural frequency

%% Q1.2 - Closed-loop step response from Simulink (schema2.slx)
% C(s) and Sigma(s) are grouped into a single block L(s) because C(s) alone
% is improper (2 zeros, 1 pole) and cannot be simulated on its own.
[a, b, c, d] = linmod('schema2');
sys_cl = ss(a, b, c, d)

figure;
step(sys_cl); grid on;
title('Closed-loop step response \theta / \theta_c (schema2.slx)');

%% State-space realisation of the plant with two outputs [theta; q]
% theta/delta_r = 5/(s^2-1) and q/delta_r = 5s/(s^2-1)
sys_tf   = tf({[0 5]; [5 0]}, {[1 0 -1]; [1 0 -1]})
sys_simo = minreal(ss(sys_tf))
