% RUNCALIBRATION  Static calibration of the IMU (script, provided by the course).
%
% Acquires T_calibration seconds of data with the IMU lying flat and still,
% then computes the mean and variance of each sensor:
%   ACC0, MAG0, GYR0       : mean accelerometer / magnetometer / gyrometer
%   ACCVAR, MAGVAR, GYRVAR : corresponding variances
% Requires in the workspace: useSimulation, COM, dt and, in simulation
% mode, dataDir (folder containing simimu_static.mat).

if useSimulation
    if exist('dataDir', 'var')
        staticFile = fullfile(dataDir, 'simimu_static.mat');
    else
        staticFile = 'simimu_static.mat';
    end
    imu411('open', COM, staticFile);
else
    imu411('open', COM);
    disp('Place the IMU flat and press any key to start the calibration acquisition');
    pause;
end
dd = [];
T_calibration = 10;
for t = 0:dt:T_calibration
    dd = [dd imu411('read')]; %#ok<AGROW>
end
imu411('close');
disp('Calibration acquisition finished');
% Clean-up: on a time-out the 'read' function returns NaN, these samples
% must be removed
ind = find(~isnan(dd(1,:)));
dd = dd(:, ind);

MAG0 = mean(dd(8:10,:), 2);
ACC0 = mean(dd(5:7,:), 2);
GYR0 = mean(dd(2:4,:), 2);
MAGVAR = var(dd(8:10,:)')';
ACCVAR = var(dd(5:7,:)')';
GYRVAR = var(dd(2:4,:)')';
