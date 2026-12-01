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
% Tuning (lab values in brackets: qa = 1e-4, raScale = 100)
% - qa: error of the gyro integration over one step. The gyro noise
%   integrated over dt gives dt^2*GYRVAR = about 1e-9 rad^2; 1e-8 keeps a
%   margin. With 1e-4 rad^2 per step the accelerometer dominates and the
%   filter behaves almost like the accelerometer-only one.
% - ra: 1e3 x calibrated accelerometer variance (about 0.03 g^2): the
%   inertial acceleration of the shaking phase is treated as noise.
qa = run_option(RUN_OPTIONS, 'qa', 1e-8);                 % Process noise on the roll angle [rad^2]
ra = run_option(RUN_OPTIONS, 'raScale', 1e3)*ACCVAR(2:3); % Accelerometer measurement noise (y, z) [g^2]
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
