%KALMAN3D_EKF_GYRO_BIAS  3D attitude EKF with gyrometer bias estimation (gyro as control input).
%
% Purpose
%   Same structure as kalman3d_ekf_gyro_as_input.m, but the state is
%   augmented with the three gyrometer biases so that a slowly varying
%   bias can be estimated (answer to the lab discussion question).
%     State       : X = [q0 q1 q2 q3 bx by bz]'   (biases in deg/s)
%     Model       : q(k+1) = (I + dt/2*Omega(u(k) - b(k))) q(k),  b(k+1) = b(k)
%                   (+ process noise w ~ N(0, Q)),  u = gyro readings
%     Measurement : y = [M'*ACC0; M'*MAG0] + v,   M = quat2M(q)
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
%   Figure 3: estimated gyro bias over time (final value printed).
%   Workspace: obs, xtrue, xhat (estimated state history, rows 5:7 = biases).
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
% Bias test: constant offset [deg/s] added to the simulated gyro readings
% after the calibration (the simulated data sets contain no gyro bias).
% [0 0 0] = data used as recorded.
ADDED_GYRO_BIAS = run_option(RUN_OPTIONS, 'ADDED_GYRO_BIAS', [0 0 0]);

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
% Tuning (lab values in brackets: qa = 1e-3, qb = 1e-3, ra = 1e-3)
% - qa = 1e-8 and ra = 1e-2 g^2: same reasoning as in
%   kalman3d_ekf_gyro_as_input.m (accurate gyro-driven prediction,
%   inertial acceleration counted as accelerometer noise).
% - qb: random walk of the bias, 1e-6 (deg/s)^2 per step, i.e. 0.01 deg/s
%   std after 1 s. The lab value 1e-3 lets the bias wander by 0.3 deg/s in
%   one second: the bias states then absorb the attitude errors of the
%   shaking phase (several deg/s of spurious bias).
qa = run_option(RUN_OPTIONS, 'qa', 1e-8);    % Process noise on the quaternion
qb = run_option(RUN_OPTIONS, 'qb', 1e-6);    % Process noise on the gyro biases [(deg/s)^2]
ra = run_option(RUN_OPTIONS, 'ra', 1e-2);    % Accelerometer measurement noise [g^2]
rm = MAGVAR(1:3);               % Magnetometer measurement noise (from calibration)
Q = diag([qa qa qa qa qb qb qb]);
R = diag([ra ra ra rm(1) rm(2) rm(3)]);
X = [1 0 0 0 GYR0(1) GYR0(2) GYR0(3)]';  % State: quaternion, biases (initialised with the calibration mean)
pb0 = run_option(RUN_OPTIONS, 'pb0', 1000);  % Initial bias variance [(deg/s)^2] (0 with qb = 0: bias not estimated)
P = diag([1000 1000 1000 1000 pb0 pb0 pb0]);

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
    if useSimulation
        d(2:4) = d(2:4) + ADDED_GYRO_BIAS(:);   % artificial gyro bias (bias test)
    end
    obs(:, end+1) = d;
    xtrue(:, end+1) = xt;

    % Predict: quaternion kinematics driven by the bias-corrected gyrometer
    q0 = X(1); q1 = X(2); q2 = X(3); q3 = X(4);
    F = eye(7) + ...
        (pi/180)*(dt/2)*...
        [0 -(d(2)-X(5)) -(d(3)-X(6)) -(d(4)-X(7)) 0 0 0
        d(2)-X(5) 0 (d(4)-X(7)) -(d(3)-X(6)) 0 0 0
        (d(3)-X(6)) -(d(4)-X(7)) 0 d(2)-X(5) 0 0 0
        (d(4)-X(7)) (d(3)-X(6)) -(d(2)-X(5)) 0 0 0 0
        zeros(3,7)];
    % Jacobian of the prediction: d(q(k+1))/d(b) = -(pi/180)*dt/2*Xi(q).
    % This coupling is what makes the biases observable through the
    % accelerometer / magnetometer innovations.
    Xi = [-q1 -q2 -q3
           q0 -q3  q2
           q3  q0 -q1
          -q2  q1  q0];
    Fjac = F;
    Fjac(1:4, 5:7) = -(pi/180)*(dt/2)*Xi;
    X = F*X;                    % f(X)
    P = Fjac*P*Fjac' + Q;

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
    H = [Hacc zeros(3);
         Hmag zeros(3)];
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

%% ESTIMATED GYROMETER BIAS
% Rows 5:7 of xhat hold the bias states [bx by bz] in deg/s. In the
% simulated data sets the gyrometer readings are the true body rates plus
% zero-mean white noise added by imu411 (no bias), so with ADDED_GYRO_BIAS
% = [0 0 0] the estimates should stay close to zero. With a non-zero
% ADDED_GYRO_BIAS they should converge to the added offset.
if ~isempty(xhat)
    tb = obs(1, :) - obs(1, 1);
    cols = {'r', 'g', 'b'};
    figBias = figure('Name', [mfilename ': gyro bias'], 'NumberTitle', 'off');
    hold on;
    for k = 1:3
        plot(tb, xhat(4+k, :), cols{k});
    end
    if useSimulation
        for k = 1:3
            plot(tb([1 end]), ADDED_GYRO_BIAS(k)*[1 1], [cols{k} '--']);
        end
        legend({'b_x estimated', 'b_y estimated', 'b_z estimated', ...
                'b_x true', 'b_y true', 'b_z true'}, 'Location', 'best');
        % Zoom on the true bias: the transient of the first samples (large
        % initial bias covariance) is clipped
        ylim([min(ADDED_GYRO_BIAS) - 1.5, max(ADDED_GYRO_BIAS) + 1.5]);
    else
        legend({'b_x', 'b_y', 'b_z'}, 'Location', 'best');
    end
    grid on;
    box on;
    xlim(tb([1 end]));
    xlabel('time [s]');
    ylabel('gyro bias [deg/s]');
    title(sprintf('Estimated gyrometer bias (added bias = [%g %g %g] deg/s)', ADDED_GYRO_BIAS));
    fprintf('\n%s: final estimated gyro bias [deg/s]: bx = %+.4f, by = %+.4f, bz = %+.4f\n', ...
        mfilename, xhat(5, end), xhat(6, end), xhat(7, end));
    fprintf('  (initial value from the calibration GYR0: %+.4f, %+.4f, %+.4f)\n', ...
        GYR0(1), GYR0(2), GYR0(3));
    if useSimulation
        fprintf('  true added bias: %+.4f, %+.4f, %+.4f\n', ADDED_GYRO_BIAS);
        for k = 1:3     % time after which the estimate stays within 0.1 deg/s of the truth
            outside = find(abs(xhat(4+k, :) - ADDED_GYRO_BIAS(k)) > 0.1, 1, 'last');
            if isempty(outside)
                tIn = tb(1);
            elseif outside < numel(tb)
                tIn = tb(outside + 1);
            else
                tIn = NaN;
            end
            fprintf('  axis %d: within 0.1 deg/s of the true bias for good after t = %.2f s\n', k, tIn);
        end
    end
    if SAVE_FIGURES
        save_figure(figBias, rootDir, [FIG_TAG '_bias']);
    end
end
