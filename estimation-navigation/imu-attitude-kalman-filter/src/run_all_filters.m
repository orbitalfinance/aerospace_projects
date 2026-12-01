function results = run_all_filters(saveFigures)
%RUN_ALL_FILTERS  Runs every filter in simulation mode and prints the comparison tables of the README.
%
% Purpose
%   Runs the six filter scripts (and the basic 3D EKF, i.e.
%   kalman3d_ekf_gyro_as_input.m with USE_GYRO = false) in simulation
%   mode, with the lab tuning and with the current (retuned) default
%   tuning, then prints:
%     1. the Q/R study of the accelerometer-only spirit level,
%     2. the RMSE table of all filters (whole run, rotation phase and
%        lateral shaking phase),
%     3. the gyro bias test (constant bias added to the simulated gyro).
%   It also draws comparison figures.
%
% Inputs
%   saveFigures : (optional, default false) true to write the figures as
%                 PNG files (110 dpi) in the figures/ folder.
%
% Outputs
%   results : struct array, one element per run (name, options, RMSE
%             values and attitude_error_report output).
%
% How to run
%   >> run_all_filters          % about 2 minutes, no live animation
%   >> run_all_filters(true)    % same, and update figures/
%   Every run uses the same random seed (SEED = 1), so the printed numbers
%   are reproducible.
%
% Santo Mancuso, Vincenzo Cavalieri - ISAE-SUPAERO, 2022

if nargin < 1
    saveFigures = false;
end
srcDir = fileparts(mfilename('fullpath'));
rootDir = fileparts(srcDir);
addpath(fullfile(rootDir, 'lib'));
tStart = tic;

% Lateral shaking phase of the manoeuvres: the noise-free accelerometer
% norm differs from 1 g only while the IMU is translated.
shake2D = shaking_phase(fullfile(rootDir, 'data', 'simimu_2Dmaneuver.mat'));
shake3D = shaking_phase(fullfile(rootDir, 'data', 'simimu_3Dmaneuver.mat'));
fprintf('Lateral shaking phase: 2D manoeuvre %.2f-%.2f s, 3D manoeuvre %.2f-%.2f s\n', shake2D, shake3D);

base = struct('SHOW_ANIMATION', false, 'SAVE_FIGURES', false, 'SEED', 1);
results = struct('name', {}, 'label', {}, 'opts', {}, 'err', {}, 'xhat', {}, 'log', {}, 'ACCVAR', {});

%% 1. Accelerometer-only spirit level: effect of Q and R
fprintf('\n=== 1. Accelerometer-only roll filter: effect of Q and R ===\n');
accCases = {
    'baseline: Q = 1e-3, R = ACCVAR',      struct('qa', 1e-3, 'raScale', 1)
    'Q = 1e-5, R = ACCVAR',                struct('qa', 1e-5, 'raScale', 1)
    'Q = 1e-2, R = ACCVAR',                struct('qa', 1e-2, 'raScale', 1)
    'Q = 1e-3, R = 1e4 x ACCVAR',          struct('qa', 1e-3, 'raScale', 1e4)
    };
accRes = struct('label', {}, 'err', {});
fprintf('%-34s %10s %10s %10s %10s\n', 'tuning', 'Q/R', 'RMSE all', 'rotation', 'shaking');
for k = 1:size(accCases, 1)
    opts = merge(base, accCases{k, 2});
    r = run_filter(srcDir, 'kalman2d_roll_accel_only', opts, accCases{k, 1});
    results(end+1) = r; %#ok<AGROW>
    accRes(k).label = accCases{k, 1};
    accRes(k).err = r.err;
    [mAll, mRot, mShk] = phase_rmse(r.err.t, r.err.eulErr(:, 3), shake2D);
    fprintf('%-34s %10.2g %10.3f %10.3f %10.3f\n', accCases{k, 1}, ...
        opts.qa/(opts.raScale*mean(r.ACCVAR(2:3))), mAll, mRot, mShk);
end
fprintf('(RMSE of the roll angle in deg; rotation = 1 s to start of shaking, shaking = shaking phase)\n');

%% 2. All filters: lab tuning vs. current tuning
fprintf('\n=== 2. All filters: RMSE with respect to the simulated truth ===\n');
filters = {
 % script                          label                        mode  lab tuning                                                    extra options
 'kalman2d_roll_accel_only',      '2D accelerometer only',      '2D', struct('qa', 1e-3, 'raScale', 1),                            struct()
 'kalman2d_roll_gyro_as_sensor',  '2D gyro as sensor',          '2D', struct('qa', 1e-3, 'qw', 1e-3, 'raScale', 1e4, 'rgScale', 0.1), struct()
 'kalman2d_roll_gyro_as_input',   '2D gyro as input',           '2D', struct('qa', 1e-4, 'raScale', 100),                          struct()
 'kalman3d_ekf_gyro_as_input',    '3D basic (acc + mag)',       '3D', struct('qa', 1e-4, 'ra', 1e-4),                              struct('USE_GYRO', false)
 'kalman3d_ekf_gyro_as_sensor',   '3D gyro as sensor (7 states)','3D', struct('qa', 1e-4, 'qw', 1e-4, 'ra', 1e-6),                struct()
 'kalman3d_ekf_gyro_as_input',    '3D gyro as input (4 states)', '3D', struct('qa', 1e-4, 'ra', 1e-4),                             struct()
 'kalman3d_ekf_gyro_bias',        '3D gyro bias (7 states)',    '3D', struct('qa', 1e-3, 'qb', 1e-3, 'ra', 1e-3),                  struct()
 };
figTags = {'', '', '', 'ekf3d_basic', 'kalman3d_ekf_gyro_as_sensor', 'kalman3d_ekf_gyro_as_input', ''};
labTags = {'', '', '', '', 'kalman3d_ekf_gyro_as_sensor_lab', '', ''};
nF = size(filters, 1);
tab = nan(nF, 2, 3);    % filter x (lab, current) x (all, rotation, shaking)
eul = nan(nF, 2, 3);    % 3D only: yaw, pitch, roll RMSE
errHist = cell(nF, 2);
for i = 1:nF
    for v = 1:2
        if v == 1
            if i == 1
                continue;   % the accelerometer-only filter keeps its lab tuning
            end
            opts = merge(merge(base, filters{i, 4}), filters{i, 5});
            tag = labTags{i};
            label = [filters{i, 2} ' (lab tuning)'];
        else
            opts = merge(base, filters{i, 5});
            tag = figTags{i};
            label = filters{i, 2};
        end
        if ~isempty(tag)
            opts.SAVE_FIGURES = saveFigures;
            opts.FIG_TAG = tag;
        end
        r = run_filter(srcDir, filters{i, 1}, opts, label);
        results(end+1) = r; %#ok<AGROW>
        if strcmp(filters{i, 3}, '2D')
            e = r.err.eulErr(:, 3);
            sh = shake2D;
        else
            e = r.err.angErr;
            sh = shake3D;
            eul(i, v, :) = r.err.rmse;
        end
        [tab(i, v, 1), tab(i, v, 2), tab(i, v, 3)] = phase_rmse(r.err.t, e, sh);
        errHist{i, v} = struct('t', r.err.t, 'e', e);
    end
end
tab(1, 1, :) = tab(1, 2, :);
errHist{1, 1} = errHist{1, 2};
fprintf('%-30s | %-26s | %-26s\n', '', 'lab tuning', 'current tuning');
fprintf('%-30s | %8s %8s %8s | %8s %8s %8s\n', 'filter', 'all', 'rotation', 'shaking', 'all', 'rotation', 'shaking');
for i = 1:nF
    fprintf('%-30s | %8.3f %8.3f %8.3f | %8.3f %8.3f %8.3f\n', filters{i, 2}, tab(i, 1, :), tab(i, 2, :));
end
fprintf('(deg; 2D: roll error, 3D: total attitude error angle 2*acos(|qhat.q|))\n');
fprintf('\n3D filters, RMSE of yaw / pitch / roll over the whole run [deg]\n');
for i = 4:nF
    fprintf('%-30s | lab: %7.3f %7.3f %7.3f | current: %7.3f %7.3f %7.3f\n', filters{i, 2}, eul(i, 1, :), eul(i, 2, :));
end

%% 3. Gyro bias test
fprintf('\n=== 3. Gyro bias filter with an artificial constant gyro bias ===\n');
opts = merge(base, struct('ADDED_GYRO_BIAS', [1 -1 0.5], 'SAVE_FIGURES', saveFigures, 'FIG_TAG', 'gyro_bias_test'));
r = run_filter(srcDir, 'kalman3d_ekf_gyro_bias', opts, '3D gyro bias, added bias [1 -1 0.5] deg/s');
results(end+1) = r;
[bAll, bRot, bShk] = phase_rmse(r.err.t, r.err.angErr, shake3D);
fprintf('%s', r.log(strfind(r.log, 'final estimated'):end));
fprintf('Total attitude error angle RMSE: all %.3f, rotation %.3f, shaking %.3f deg\n', bAll, bRot, bShk);
% Same added bias, but with the bias states frozen at their initial value
% (qb = 0, pb0 = 0): the filter then behaves like the gyro-as-input filter
% and shows what the bias does when it is not estimated.
opts = merge(base, struct('ADDED_GYRO_BIAS', [1 -1 0.5]));
r = run_filter(srcDir, 'kalman3d_ekf_gyro_bias', merge(opts, struct('qb', 0, 'pb0', 0)), ...
    '3D gyro bias, added bias, bias states frozen (qb = 0, P0 = 0)');
results(end+1) = r;
[fAll, fRot, fShk] = phase_rmse(r.err.t, r.err.angErr, shake3D);
fprintf('Same added bias, bias estimation disabled: total attitude error angle RMSE: all %.3f, rotation %.3f, shaking %.3f deg\n', ...
    fAll, fRot, fShk);

%% Comparison figures
figs = gobjects(0);
% Accelerometer-only Q/R study
figs(end+1) = figure('Name', 'Accelerometer-only roll: Q/R study', 'NumberTitle', 'off', 'Position', [100 100 900 600]);
cols = lines(numel(accRes));
subplot(2, 1, 1);
plot(accRes(1).err.t, accRes(1).err.eulTrue(:, 3), 'k', 'LineWidth', 1.2);
hold on;
for k = 1:numel(accRes)
    plot(accRes(k).err.t, accRes(k).err.eulHat(:, 3), '-.', 'Color', cols(k, :));
end
grid on; box on;
xlim(accRes(1).err.t([1 end]));
ylabel('roll [deg]');
legend([{'true'}, {accRes.label}], 'Location', 'southwest');
title('Accelerometer-only roll filter: estimate for four (Q, R) tunings');
subplot(2, 1, 2);
hold on;
for k = 1:numel(accRes)
    plot(accRes(k).err.t, accRes(k).err.eulErr(:, 3), 'Color', cols(k, :));
end
xline(shake2D, 'k:', 'HandleVisibility', 'off');
grid on; box on;
xlim(accRes(1).err.t([1 end]));
xlabel('time [s]');
ylabel('roll error [deg]');
title('Roll error (dotted lines: lateral shaking phase)');

% 2D filters
figs(end+1) = figure('Name', '2D roll filters: comparison', 'NumberTitle', 'off', 'Position', [100 100 900 600]);
names2D = filters(1:3, 2);
subplot(2, 1, 1);
hold on;
for i = 1:3
    plot(errHist{i, 2}.t, errHist{i, 2}.e);
end
xline(shake2D, 'k:', 'HandleVisibility', 'off');
grid on; box on;
xlim(accRes(1).err.t([1 end]));
ylabel('roll error [deg]');
legend(names2D, 'Location', 'southwest');
title('2D roll filters, current tuning: roll error');
subplot(2, 1, 2);
hold on;
c2 = lines(3);
for i = 2:3
    plot(errHist{i, 1}.t, errHist{i, 1}.e, '--', 'Color', c2(i, :));
end
for i = 2:3
    plot(errHist{i, 2}.t, errHist{i, 2}.e, '-', 'Color', c2(i, :), 'LineWidth', 1.2);
end
xline(shake2D, 'k:', 'HandleVisibility', 'off');
grid on; box on;
xlim(accRes(1).err.t([1 end]));
xlabel('time [s]');
ylabel('roll error [deg]');
legend([strcat(names2D(2:3), ' (lab tuning)'); strcat(names2D(2:3), ' (current)')], 'Location', 'southwest');
title('Filters with the gyrometer: lab tuning (dashed) vs. current tuning (solid)');

% 3D filters
figs(end+1) = figure('Name', '3D filters: comparison', 'NumberTitle', 'off', 'Position', [100 100 900 600]);
ttl = {'lab tuning', 'current tuning'};
for v = 1:2
    subplot(2, 1, v);
    for i = 4:nF
        semilogy(errHist{i, v}.t, max(errHist{i, v}.e, 1e-3));
        hold on;
    end
    xline(shake3D, 'k:', 'HandleVisibility', 'off');
    grid on; box on;
    xlim(errHist{4, v}.t([1 end]));
    ylim([1e-2 2e2]);
    ylabel('attitude error [deg]');
    legend(filters(4:nF, 2), 'Location', 'northwest');
    title(['3D filters, total attitude error angle: ' ttl{v}]);
end
xlabel('time [s]');

% RMSE bar chart
figs(end+1) = figure('Name', 'RMSE comparison', 'NumberTitle', 'off', 'Position', [100 100 900 450]);
b = bar(categorical(filters(:, 2), filters(:, 2)), [tab(:, 1, 1) tab(:, 2, 1)]);
set(gca, 'YScale', 'log');
ylim([0.1 100]);
grid on; box on;
ylabel('RMSE [deg]');
legend(b, {'lab tuning', 'current tuning'}, 'Location', 'north', 'Orientation', 'horizontal');
title('RMSE over the whole run (2D: roll, 3D: total attitude error angle)');
for v = 1:2
    text(b(v).XEndPoints, b(v).YEndPoints, compose('%.2f', b(v).YData), ...
        'HorizontalAlignment', 'center', 'VerticalAlignment', 'bottom', 'FontSize', 8);
end

if saveFigures
    figNames = {'roll_accel_only_tunings', 'roll_2d_comparison', 'attitude_3d_comparison', 'rmse_comparison'};
    for k = 1:numel(figs)
        save_figure(figs(k), rootDir, figNames{k});
    end
end
fprintf('\nrun_all_filters: %d runs in %.1f s\n', numel(results), toc(tStart));
end

%% Local functions
function r = run_filter(srcDir, name, opts, label)
% Runs one filter script with the given options.
[err, xhat, txt, accVar] = run_script(fullfile(srcDir, [name '.m']), opts);
r = struct('name', name, 'label', label, 'opts', opts, 'err', err, 'xhat', xhat, ...
    'log', txt, 'ACCVAR', accVar);
close all;
end

function [attErr, xhat, txt, ACCVAR] = run_script(scriptFile, RUN_OPTIONS) %#ok<INUSD>
% The script clears every variable of this workspace except RUN_OPTIONS
% and leaves its results (attErr, xhat, ACCVAR) here.
txt = evalc('run(scriptFile)');
end

function s = merge(s, t)
f = fieldnames(t);
for k = 1:numel(f)
    s.(f{k}) = t.(f{k});
end
end

function sh = shaking_phase(file)
s = load(file);
o = s.simu.obs.Data;
t = o(:, 1) - o(1, 1);
dev = abs(vecnorm(o(:, 5:7), 2, 2) - 1);
idx = find(dev > 1e-3);
sh = [t(idx(1)) t(idx(end))];
end

function [mAll, mRot, mShk] = phase_rmse(t, e, sh)
t = t(:);
e = e(:);
mAll = sqrt(mean(e.^2));
mRot = sqrt(mean(e(t >= 1 & t < sh(1)).^2));
mShk = sqrt(mean(e(t >= sh(1) & t <= sh(2)).^2));
end
