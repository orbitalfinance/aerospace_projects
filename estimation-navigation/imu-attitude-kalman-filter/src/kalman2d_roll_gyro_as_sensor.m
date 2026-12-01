%KALMAN2D_ROLL_GYRO_AS_SENSOR  "Enhanced spirit level": roll + roll rate EKF, gyrometer used as a sensor.
%
% Purpose
%   Estimates the roll angle and roll rate of the IMU with an Extended
%   Kalman Filter fusing the x-gyrometer and the y/z accelerometers.
%     State       : X = [theta_x; dtheta_x/dt]                 [rad; rad/s]
%     Model       : X(k+1) = [1 dt; 0 1] X(k) + w,   w ~ N(0, Q)
%     Measurement : [g_x; a_y; a_z] = [X(2); sin(X(1)); cos(X(1))] + v
%     Jacobian    : H = [0 1; cos(X(1)) 0; -sin(X(1)) 0]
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
simFile = fullfile(dataDir, 'simimu_2Dmaneuver.mat');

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
% Tuning (lab values in brackets: qa = qw = 1e-3, raScale = 1e4, rgScale = 0.1)
% - qa: the angle is the integral of the rate state, so its own process
%   noise only covers the discretisation error. With qa = 1e-3 rad^2 per
%   step the accelerometer could pull the angle by several degrees per
%   step during the lateral shaking; 1e-8 rad^2 (0.006 deg per step) is of
%   the order of the integrated gyro noise.
% - qw: random walk on the roll rate (angular acceleration). Not critical
%   (0.1, 1 and 10 (rad/s)^2 per step gave identical results) because the
%   gyro measurement noise is much smaller and drives the rate state.
% - rg: calibrated gyro variance (no extra weight).
% - ra: 1e3 x calibrated accelerometer variance (about 0.03 g^2, i.e.
%   0.17 g std): the inertial acceleration of the shaking phase (up to
%   0.27 g) is treated as measurement noise, not as a rotation.
qa = run_option(RUN_OPTIONS, 'qa', 1e-8);                         % Process noise on the angle [rad^2]
qw = run_option(RUN_OPTIONS, 'qw', 1e-2);                         % Process noise on the rate [(rad/s)^2]
ra = run_option(RUN_OPTIONS, 'raScale', 1e3)*ACCVAR(2:3);         % Accelerometer measurement noise (y, z) [g^2]
rg = run_option(RUN_OPTIONS, 'rgScale', 1)*deg2rad(1)^2*GYRVAR(1);% Gyrometer measurement noise [(rad/s)^2]
Q = diag([qa qw]);
R = diag([rg; ra]);                  % Same order as the measurement vector Y
X = [0 0]';                          % State: roll angle (rad), roll rate (rad/s)
P = diag([deg2rad(10)^2; deg2rad(10)^2]);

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
    t = d(1);
    if isnan(t)                 % Serial time-out: skip this sample
        continue;
    end
    obs(:, end+1) = d;
    xtrue(:, end+1) = xt;

    % Predict
    F = [1 dt; 0 1];
    X = F*X;
    P = F*P*F' + Q;

    % Update
    Y = [pi/180*d(2); d(6); d(7)];
    Yhat = [X(2); sin(X(1)); cos(X(1))];
    H = [0 1; cos(X(1)) 0; -sin(X(1)) 0];
    S = H*P*H' + R;
    K = P*H'/S;
    X = X + K*(Y - Yhat);
    P = P - K*S*K';

    % Update visualisation
    xhat(:, end+1) = [angle2quat(0, 0, X(1))'; zeros(3,1)];
    DCM_k = angle2dcm(0, 0, X(1), 'ZYX');
    if SHOW_ANIMATION
        update3D;
    end
end
imu411('close');

%% ERROR WITH RESPECT TO THE SIMULATED TRUTH
% RMSE of the roll angle, printed in the
% command window, and a new figure with the estimate vs. the truth and the
% error over time (see lib/attitude_error_report.m). Only meaningful in
% simulation mode: on the real IMU no true attitude is available.
if useSimulation
    attErr = attitude_error_report(obs, xtrue, xhat, '2D', mfilename);
    if SAVE_FIGURES
        save_figure(gcf, rootDir, [FIG_TAG '_error']);
    end
end
