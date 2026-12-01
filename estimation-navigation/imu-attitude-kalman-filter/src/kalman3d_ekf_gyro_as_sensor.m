%KALMAN3D_EKF_GYRO_AS_SENSOR  3D attitude EKF (quaternion + body rates), gyrometer used as a sensor.
%
% Purpose
%   Estimates the full 3D attitude of the IMU with an Extended Kalman
%   Filter fusing accelerometer, magnetometer and gyrometer.
%     State       : X = [q0 q1 q2 q3 p q r]'   (attitude quaternion, body rates in rad/s)
%     Model       : q(k+1) = (I + dt/2*Omega(p,q,r)) q(k),  [p q r](k+1) = [p q r](k)
%                   (+ process noise w ~ N(0, Q))
%     Measurement : y = [M'*ACC0; M'*MAG0; p; q; r] + v,   v ~ N(0, R)
%                   M = quat2M(q), ACC0 / MAG0 = gravity and magnetic field
%                   measured during the calibration (reference frame).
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
%   Workspace: obs, xtrue, xhat (estimated state history).
%
% How to run
%   Run this script from MATLAB (Aerospace Toolbox required). Set
%   useSimulation = false to use the real IMU. The script stops at the end
%   of the simulated data set or when the figure is closed.
%
% Santo Mancuso, Vincenzo Cavalieri - ISAE-SUPAERO, 2022

%% CONFIGURATION and INITIALISATION
if ~exist('RUN_OPTIONS', 'var')
    RUN_OPTIONS = struct();     % optional overrides of the settings below (see run_all_filters.m)
end
clearvars -except RUN_OPTIONS; clear global; close all; clc;
rootDir = fileparts(fileparts(mfilename('fullpath')));
dataDir = fullfile(rootDir, 'data');
addpath(fullfile(rootDir, 'lib'), dataDir);

dt = 0.01;                      % IMU sample time [s] (100 Hz)
COM = 'COM5';                   % Serial port of the IMU (hardware mode only)
useSimulation = true;           % true: replay simulated data, false: real IMU
useSimulation_visuals = useSimulation;
simFile = fullfile(dataDir, 'simimu_3Dmaneuver.mat');

% Display and output switches
SHOW_ANIMATION = run_option(RUN_OPTIONS, 'SHOW_ANIMATION', true);  % live 3D box + Euler angles (figure 1)
if ~usejava('desktop')
    SHOW_ANIMATION = false;     % no live animation in batch / no-display runs
end
SAVE_FIGURES = run_option(RUN_OPTIONS, 'SAVE_FIGURES', false);  % write the result figures to figures/
FIG_TAG = run_option(RUN_OPTIONS, 'FIG_TAG', mfilename);        % base name of the saved figures
rng(run_option(RUN_OPTIONS, 'SEED', 1));                        % reproducible simulated sensor noise

%% CALIBRATION
% Static acquisition: sensor means (ACC0, MAG0, GYR0) and variances
% (ACCVAR, MAGVAR, GYRVAR). Run at every start so that the calibration and
% the filter always use the same mode (simulation or hardware).
runcalibration;

%% 3D display of the IMU box
if SHOW_ANIMATION
    launch3D;
end

%% Attitude estimation
% Tuning (lab values in brackets: qa = qw = 1e-4, ra = 1e-6)
% - qa: process noise on the quaternion. The quaternion is propagated by
%   the rate states, so only the discretisation error remains: 1e-8. With
%   1e-4 the quaternion is free to follow every accelerometer reading.
% - qw: random walk on the body rates (angular acceleration). Results are
%   the same from 1e-2 to 1 (rad/s)^2 per step because the gyro
%   measurement drives the rate states.
% - ra: 1e-2 g^2 (0.1 g std) instead of 1e-6 g^2. The lab value is 30
%   times smaller than the calibrated sensor noise (ACCVAR, about 3e-5 g^2)
%   and ignores the inertial acceleration, so the filter followed the
%   lateral shaking (up to 0.29 g) as if it were a rotation.
% - rm, rg: calibrated variances. The gyro variance is converted from
%   (deg/s)^2 to (rad/s)^2 because the gyro measurement is used in rad/s.
qa = run_option(RUN_OPTIONS, 'qa', 1e-8);                     % Process noise on the quaternion
qw = run_option(RUN_OPTIONS, 'qw', 1e-2);                     % Process noise on p, q, r [(rad/s)^2]
ra = run_option(RUN_OPTIONS, 'ra', 1e-2);                     % Accelerometer measurement noise [g^2]
rm = MAGVAR(1:3)';                                            % Magnetometer measurement noise [gauss^2]
rg = run_option(RUN_OPTIONS, 'rgScale', 1)*deg2rad(1)^2*GYRVAR(1:3)';  % Gyrometer noise [(rad/s)^2]
% Former tuning experiment: very large values, so that the magnetometer
% and the gyrometer are almost ignored (accelerometer-only behaviour, yaw
% not observable). Uncomment to reproduce it:
% rm = (10e5)*ones(1,3);
% rg = (10e5)*ones(1,3);
Q = diag([qa qa qa qa qw qw qw]);
R = diag([ra ra ra rm(1) rm(2) rm(3) rg(1) rg(2) rg(3)]);
X = [1 0 0 0 0 0 0]';           % State: quaternion + p,q,r
P = 1000*eye(7);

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
while ii < nSamples && (~SHOW_ANIMATION || ishghandle(thg_est))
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

    % Predict
    q0 = X(1); q1 = X(2); q2 = X(3); q3 = X(4);
    % Transition matrix: q(k+1) = (I + dt/2*Omega(p,q,r)) q(k)
    F = eye(7) + (dt/2)*[0 -X(5) -X(6) -X(7) 0 0 0
                         X(5) 0 X(7) -X(6) 0 0 0
                         X(6) -X(7) 0 X(5) 0 0 0
                         X(7) X(6) -X(5) 0 0 0 0
                         zeros(3,7)];
    % Jacobian of the prediction: also includes d(q(k+1))/d(p,q,r) = dt/2*Xi(q)
    Xi = [-q1 -q2 -q3
           q0 -q3  q2
           q3  q0 -q1
          -q2  q1  q0];
    Fjac = F;
    Fjac(1:4, 5:7) = (dt/2)*Xi;
    X = F*X;
    P = Fjac*P*Fjac' + Q;

    % Update
    Y = [d(5)                   % accX
         d(6)                   % accY
         d(7)                   % accZ
         d(8)                   % Magnetometer X
         d(9)                   % Magnetometer Y
         d(10)                  % Magnetometer Z
         deg2rad(d(2))          % Gyroscope X
         deg2rad(d(3))          % Gyroscope Y
         deg2rad(d(4))];        % Gyroscope Z
    M = quat2M(X(1:4))';
    Yhat = [M*ACC0;
            M*MAG0;
            X(5);
            X(6);
            X(7)];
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
    H = [Hacc zeros(3);
         Hmag zeros(3);
         zeros(3,4) eye(3)];
    G = H*P*H' + R;
    K = P*H'/G;
    X = X + K*(Y - Yhat);
    X(1:4) = X(1:4)/norm(X(1:4));
    P = (eye(7) - K*H)*P;
    xhat(:, end+1) = X;

    % Update 3D visualisation
    DCM_k = quat2dcm(X(1:4)'/norm(X(1:4)));
    if SHOW_ANIMATION
        update3D;
    end
end
imu411('close');

%% ERROR WITH RESPECT TO THE SIMULATED TRUTH
% RMSE of yaw, pitch, roll and of the total attitude error angle, printed in the
% command window, and a new figure with the estimate vs. the truth and the
% error over time (see lib/attitude_error_report.m). Only meaningful in
% simulation mode: on the real IMU no true attitude is available.
if useSimulation
    attErr = attitude_error_report(obs, xtrue, xhat, '3D', mfilename);
    if SAVE_FIGURES
        save_figure(gcf, rootDir, [FIG_TAG '_error']);
    end
end
