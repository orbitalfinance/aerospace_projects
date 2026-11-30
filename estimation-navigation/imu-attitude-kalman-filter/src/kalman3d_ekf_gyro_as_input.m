%KALMAN3D_EKF_GYRO_AS_INPUT  3D attitude EKF (quaternion), gyrometer used as a control input.
%
% Purpose
%   Estimates the full 3D attitude of the IMU. The gyrometer drives the
%   prediction step (quaternion kinematics) and the accelerometer and
%   magnetometer correct it.
%     State       : X = [q0 q1 q2 q3]'
%     Model       : X(k+1) = (I + dt/2*Omega(u(k))) X(k) + w,   u = gyro rates [rad/s]
%     Measurement : y = [M'*ACC0; M'*MAG0] + v,   M = quat2M(X)
%
% Inputs
%   Simulation mode (default): data/simimu_static.mat (calibration) and
%   data/simimu_3Dmaneuver.mat (yaw/pitch/roll manoeuvre with true attitude).
%   Hardware mode: imu411 board on serial port COM (Windows only).
%
% Outputs
%   Figure 1: 3D view of the IMU (estimated and true attitude) and Euler
%   angles (estimated vs. true) over time.
%   Figure 2 (simulation only): estimated vs. true angles and error, with
%   the RMSE printed in the command window.
%   Workspace: obs, xtrue, xhat (estimated quaternion history).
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
COM = 'COM3';                   % Serial port of the IMU (hardware mode only)
useSimulation = true;           % true: replay simulated data, false: real IMU
useSimulation_visuals = useSimulation;
simFile = fullfile(dataDir, 'simimu_3Dmaneuver.mat');

%% CALIBRATION
% Static acquisition: sensor means (ACC0, MAG0, GYR0) and variances
% (ACCVAR, MAGVAR, GYRVAR). Run at every start so that the calibration and
% the filter always use the same mode (simulation or hardware).
runcalibration;

%% 3D display of the IMU box
launch3D;

%% Attitude estimation
qa = 0.0001;                    % Process noise
ra = 0.0001;                    % Accelerometer measurement noise
rm = MAGVAR(1:3);               % Magnetometer measurement noise (from calibration)
Q = diag([qa qa qa qa]);
R = diag([ra ra ra rm(1) rm(2) rm(3)]);
X = [1 0 0 0]';                 % State: quaternion
P = 1000*eye(4);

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
    % d(8:10) = Magnetometer  X,Y,Z (Gauss)
    t = d(1);
    if isnan(t)                 % Serial time-out: skip this sample
        continue;
    end
    obs(:, end+1) = d;
    xtrue(:, end+1) = xt;

    % Predict: quaternion kinematics driven by the gyrometer
    F = eye(4) + (pi/180)*(dt/2)*[0 -d(2) -d(3) -d(4)
                                  d(2) 0 d(4) -d(3)
                                  d(3) -d(4) 0 d(2)
                                  d(4) d(3) -d(2) 0];
    X = F*X;
    P = F*P*F' + Q;

    % Update
    Y = [d(5)                   % accX
         d(6)                   % accY
         d(7)                   % accZ
         d(8)                   % Magnetometer X
         d(9)                   % Magnetometer Y
         d(10)];                % Magnetometer Z
    M = quat2M(X(1:4))';
    Yhat = [M*ACC0;
            M*MAG0];
    q0 = X(1); q1 = X(2); q2 = X(3); q3 = X(4);
    % Jacobian of M'*v with respect to q: J1*v(1) + J2*v(2) + J3*v(3)
    J1 = 2*[q0 q1 -q2 -q3
           -q3 q2 q1 -q0
            q2 q3 q0 q1];
    J2 = 2*[q3 q2 q1 q0
            q0 -q1 q2 -q3
           -q1 -q0 q3 q2];
    J3 = 2*[-q2 q3 -q0 q1
             q1 q0 q3 q2
             q0 -q1 -q2 q3];
    Hacc = J1*ACC0(1) + J2*ACC0(2) + J3*ACC0(3);
    Hmag = J1*MAG0(1) + J2*MAG0(2) + J3*MAG0(3);
    H = [Hacc; Hmag];
    G = H*P*H' + R;
    K = P*H'/G;
    X = X + K*(Y - Yhat);
    X(1:4) = X(1:4)/norm(X(1:4));
    P = (eye(4) - K*H)*P;
    xhat(:, end+1) = X;

    % Update 3D visualisation
    DCM_k = quat2dcm(X(1:4)'/norm(X(1:4)));
    update3D;
end
imu411('close');

%% ERROR WITH RESPECT TO THE SIMULATED TRUTH
% RMSE of yaw, pitch, roll and of the total attitude error angle, printed in the
% command window, and a new figure with the estimate vs. the truth and the
% error over time (see lib/attitude_error_report.m). Only meaningful in
% simulation mode: on the real IMU no true attitude is available.
if useSimulation
    attErr = attitude_error_report(obs, xtrue, xhat, '3D', mfilename);
end
