%KALMAN2D_ROLL_GYRO_AS_INPUT  Roll EKF with the gyrometer used as a control input.
%
% Purpose
%   Estimates the roll angle of the IMU. The x-gyrometer drives the
%   prediction step (strapdown integration) and the y/z accelerometers
%   correct it.
%     State       : X = theta_x                                   [rad]
%     Model       : X(k+1) = X(k) + dt*g_x(k) + w,   w ~ N(0, Q)
%     Measurement : [a_y; a_z] = [sin(X); cos(X)] + v,   v ~ N(0, R)
%     Jacobians   : F = 1,  H = [cos(X); -sin(X)]
%
% Inputs
%   Simulation mode (default): data/simimu_static.mat (calibration) and
%   data/simimu_2Dmaneuver.mat (roll manoeuvre with true attitude).
%   Hardware mode: imu411 board on serial port COM (Windows only).
%
% Outputs
%   Figure 1: 3D view of the IMU (estimated and true attitude) and Euler
%   angles (estimated vs. true) over time.
%   Figure 2 (simulation only): estimated vs. true angles and error, with
%   the RMSE printed in the command window.
%   Workspace: obs, xtrue, xhat.
%
% How to run
%   Run this script from MATLAB (Aerospace Toolbox required). Set
%   useSimulation = false to use the real IMU. The script stops at the end
%   of the simulated data set or when the figure is closed.
%
% Santo Mancuso, Vincenzo Cavalieri - ISAE-SUPAERO, 2022

%% CONFIGURATION and INITIALISATION
clear variables; clear global; close all; clc;
rootDir = fileparts(fileparts(mfilename('fullpath')));
dataDir = fullfile(rootDir, 'data');
addpath(fullfile(rootDir, 'lib'), dataDir);

dt = 0.01;                      % IMU sample time [s] (100 Hz)
COM = 'COM5';                   % Serial port of the IMU (hardware mode only)
useSimulation = true;           % true: replay simulated data, false: real IMU
useSimulation_visuals = useSimulation;
simFile = fullfile(dataDir, 'simimu_2Dmaneuver.mat');

%% CALIBRATION
% Static acquisition: sensor means (ACC0, MAG0, GYR0) and variances
% (ACCVAR, MAGVAR, GYRVAR). Run at every start so that the calibration and
% the filter always use the same mode (simulation or hardware).
runcalibration;

%% 3D display of the IMU box
launch3D;

%% Attitude estimation
qa = 0.0001;         % Process noise on the roll angle (gyro integration error)
ra = 100*ACCVAR(2:3);% Accelerometer measurement noise (y, z)
Q = diag(qa);
R = diag(ra);
X = 0;               % State: rotation about x (rad)
P = deg2rad(10)^2;

tp = 0;
ii = 0;
obs = [];
xtrue = [];
xhat = [];
if useSimulation
    imu411('open', COM, simFile);
    simInfo = load(simFile);
    nSamples = size(simInfo.simu.obs.Data, 1);
    clear simInfo
else
    imu411('open', COM);
    nSamples = Inf;
end
while ii < nSamples && ishghandle(thg_est)
    ii = ii + 1;
    % Read sensor
    [d, xt] = imu411('read'); % Blocking read: paces the loop at 0.01 s on the real IMU
    % Reminder:
    % d(1)    = Time                (s)
    % d(2:4)  = Gyroscope     X,Y,Z (deg/s)
    % d(5:7)  = Accelerometer X,Y,Z (g)
    t = d(1);
    if isnan(t)                 % Serial time-out: skip this sample
        continue;
    end
    obs(:, end+1) = d;
    xtrue(:, end+1) = xt;

    % Predict: integrate the gyrometer (control input)
    X = X + dt*(pi/180)*d(2);
    F = 1;
    P = F*P*F' + Q;

    % Update
    Y = [d(6); d(7)];
    Yhat = [sin(X); cos(X)];
    H = [cos(X); -sin(X)];
    S = H*P*H' + R;
    K = P*H'/S;
    X = X + K*(Y - Yhat);
    P = P - K*S*K';

    % Update visualisation
    xhat(:, end+1) = [angle2quat(0, 0, X)'; zeros(3,1)];
    DCM_k = angle2dcm(0, 0, X, 'ZYX');
    update3D;
end
imu411('close');

%% ERROR WITH RESPECT TO THE SIMULATED TRUTH
% RMSE of the roll angle, printed in the
% command window, and a new figure with the estimate vs. the truth and the
% error over time (see lib/attitude_error_report.m). Only meaningful in
% simulation mode: on the real IMU no true attitude is available.
if useSimulation
    attErr = attitude_error_report(obs, xtrue, xhat, '2D', mfilename);
end
