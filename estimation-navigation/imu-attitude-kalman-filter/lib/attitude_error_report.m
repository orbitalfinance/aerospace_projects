function err = attitude_error_report(obs, xtrue, xhat, mode, scriptName, tSkip)
%ATTITUDE_ERROR_REPORT  Error of the estimated attitude with respect to the simulated truth.
%
%   err = attitude_error_report(obs, xtrue, xhat, mode, scriptName)
%   err = attitude_error_report(obs, xtrue, xhat, mode, scriptName, tSkip)
%
% Inputs
%   obs        : 12xN raw measurements, row 1 = time [s]
%   xtrue      : 13xN true state returned by imu411 in simulation mode:
%                rows 1:4   attitude quaternion [q0 q1 q2 q3]
%                rows 5:7   body rates p, q, r [rad/s]
%                rows 8:10  position
%                rows 11:13 velocity
%   xhat       : estimated state history, rows 1:4 = estimated quaternion
%   mode       : '2D' (roll only) or '3D' (yaw, pitch and roll)
%   scriptName : name used in the printed report and the figure title
%   tSkip      : (optional) initial convergence time excluded from the
%                second RMSE value [s], default 1 s
%
% Outputs
%   err : struct with fields
%         t        1xN time from the first sample [s]
%         eulHat   Nx3 estimated [yaw pitch roll] [deg]
%         eulTrue  Nx3 true [yaw pitch roll] [deg]
%         eulErr   Nx3 estimate - truth, wrapped to [-180, 180) [deg]
%         angErr   Nx1 total attitude error angle 2*acos(|qhat.qtrue|) [deg]
%         rmse     1x3 RMSE of [yaw pitch roll] over the whole run [deg]
%         rmseSkip 1x3 same, after tSkip [deg]
%         rmseAng  RMSE of the total attitude error angle [deg]
%
%   The function prints the RMSE values and opens a new figure with the
%   estimate vs. the truth and the error over time. Euler angles come from
%   quat2angle (ZYX sequence, Aerospace Toolbox), as in update3D. The total
%   attitude error angle does not depend on the Euler sequence and stays
%   meaningful near the pitch singularity.
%
% Project helper (not part of the course package).

if nargin < 6
    tSkip = 1;
end

N = min([size(obs, 2), size(xtrue, 2), size(xhat, 2)]);
err = struct();
if N == 0
    warning('attitude_error_report:empty', 'No samples to evaluate.');
    return;
end

t = obs(1, 1:N) - obs(1, 1);
qhat = xhat(1:4, 1:N)';
qtrue = xtrue(1:4, 1:N)';
% Make sure both quaternions are unit quaternions
qhat = bsxfun(@rdivide, qhat, sqrt(sum(qhat.^2, 2)));
qtrue = bsxfun(@rdivide, qtrue, sqrt(sum(qtrue.^2, 2)));

[yh, ph, rh] = quat2angle(qhat);
[yt, pt, rt] = quat2angle(qtrue);
eulHat = rad2deg([yh ph rh]);
eulTrue = rad2deg([yt pt rt]);
eulErr = mod(eulHat - eulTrue + 180, 360) - 180;   % wrap to [-180, 180)

% Total rotation between the estimated and the true attitude
% (abs() removes the q / -q ambiguity)
dq = min(abs(sum(qhat .* qtrue, 2)), 1);
angErr = rad2deg(2*acos(dq));

keep = t(:) >= tSkip;
if ~any(keep)
    keep = true(N, 1);
end
rmse = sqrt(mean(eulErr.^2, 1));
rmseSkip = sqrt(mean(eulErr(keep, :).^2, 1));
rmseAng = sqrt(mean(angErr.^2));

err.t = t;
err.eulHat = eulHat;
err.eulTrue = eulTrue;
err.eulErr = eulErr;
err.angErr = angErr;
err.rmse = rmse;
err.rmseSkip = rmseSkip;
err.rmseAng = rmseAng;

names = {'yaw', 'pitch', 'roll'};
fprintf('\n%s: attitude error with respect to the simulated truth (%d samples)\n', scriptName, N);
if strcmpi(mode, '2D')
    idx = 3;            % roll only
else
    idx = 1:3;
end
for k = idx
    fprintf('  RMSE %-5s = %7.3f deg   (after t = %.1f s: %7.3f deg)\n', ...
        names{k}, rmse(k), tSkip, rmseSkip(k));
end
if ~strcmpi(mode, '2D')
    fprintf('  RMSE total attitude error angle = %7.3f deg\n', rmseAng);
end

% Plots: estimate vs. truth (left) and error (right)
figure('Name', [scriptName ': error vs. truth'], 'NumberTitle', 'off');
nRows = numel(idx) + ~strcmpi(mode, '2D');
row = 0;
for k = idx
    row = row + 1;
    subplot(nRows, 2, 2*row - 1);
    plot(t, eulTrue(:, k), 'k', t, eulHat(:, k), 'b-.');
    grid on;
    xlim(t([1 end]));
    ylabel([names{k} ' [deg]']);
    legend({'true', 'estimated'}, 'Location', 'best');
    title([names{k} ': estimate vs. truth']);
    subplot(nRows, 2, 2*row);
    plot(t, eulErr(:, k), 'r');
    grid on;
    xlim(t([1 end]));
    ylabel('error [deg]');
    title(sprintf('%s error, RMSE = %.2f deg', names{k}, rmse(k)));
end
if ~strcmpi(mode, '2D')
    subplot(nRows, 2, [2*nRows - 1, 2*nRows]);
    plot(t, angErr, 'm');
    grid on;
    xlim(t([1 end]));
    ylabel('error [deg]');
    title(sprintf('Total attitude error angle, RMSE = %.2f deg', rmseAng));
end
xlabel('time [s]');
