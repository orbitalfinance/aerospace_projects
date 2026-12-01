%KALMAN2D_ROLL_ACCEL_ONLY  "Basic spirit level": roll estimation from the accelerometer only (EKF).
%
% Purpose
%   Estimates the roll angle theta_x of the IMU with an Extended Kalman
%   Filter that only uses the accelerometer readings along y and z.
%     State       : X = theta_x                      [rad]
%     Model       : X(k+1) = X(k) + w,   w ~ N(0, Q)   (random walk)
%     Measurement : [a_y; a_z] = [sin(X); cos(X)] + v,  v ~ N(0, R)   [g]
%     Jacobian    : H = [cos(X); -sin(X)]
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
%   Workspace: obs (raw measurements), xtrue (true state), xhat (estimated
%   quaternion + zeros).
%
% How to run
%   Run this script from MATLAB (Aerospace Toolbox required for
%   angle2quat / angle2dcm / quat2angle / quat2dcm). Set useSimulation =
%   false to use the real IMU. The script stops at the end of the simulated
%   data set or when the figure is closed.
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
% Baseline tuning of the lab. Only the ratio qa/ra matters for this
% filter (see the Q/R study in run_all_filters.m and in the README).
qa = run_option(RUN_OPTIONS, 'qa', 0.001);  % Process noise on the roll angle [rad^2]: the smaller
                                            % it is, the more the constant-angle model is trusted
ra = run_option(RUN_OPTIONS, 'raScale', 1)*ACCVAR(2:3);  % Accelerometer measurement noise (y, z) [g^2]
Q = diag(qa);
R = diag(ra);
X = 0;               % State: rotation about x (rad)
P = deg2rad(10)^2;   % Initial covariance: about 10 deg of initial error on theta_x

tp = 0;
ii = 0;
obs = [];            % Raw measurements
xtrue = [];          % True state (simulation only)
xhat = [];           % Estimated state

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
    obs(:, end+1) = d;          % Noisy sensor measurements
    xtrue(:, end+1) = xt;       % True state (only used for display)

    % Predict (the angle is modelled as constant: x(k+1) = x(k))
    F = 1;
    P = F*P*F' + Q;             % The uncertainty grows

    % Update
    Y = [d(6); d(7)];
    Yhat = [sin(X); cos(X)];    % Predicted measurement
    H = [cos(X); -sin(X)];
    S = H*P*H' + R;
    K = P*H'/S;
    X = X + K*(Y - Yhat);
    P = P - K*S*K';

    % Update visualisation
    xhat(:, end+1) = [angle2quat(0, 0, X)'; zeros(3,1)];
    DCM_k = angle2dcm(0, 0, X, 'ZYX');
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

% Tuning notes
% - Increasing Q means trusting the model less and the measurement more.
%   With a small Q the filter does not follow abrupt roll movements well;
%   with a larger Q even small variations of the state are tracked.
% - During the manoeuvre the accelerometer also senses the inertial
%   (non-gravity) acceleration along y, which this model wrongly interprets
%   as a rotation. To reject this error the model must be trusted more
%   (smaller Q) and the accelerometer less (larger R): this is the
%   trade-off between responsiveness and robustness of an accelerometer-only
%   spirit level, which motivates the use of the gyrometer (see the
%   kalman2d_roll_gyro_* scripts).
