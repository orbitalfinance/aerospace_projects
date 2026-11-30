%TERRAIN_NAVIGATION_PARTICLE_FILTER  Terrain-aided navigation of an AUV with a bootstrap particle filter.
%
% Purpose
%   An Autonomous Underwater Vehicle (AUV) sails east between southern
%   Sardinia and Italy. It measures the sea-floor depth below it (depth
%   gauge + acoustic altimeter) and carries a bathymetric map on board.
%   Its forward speed is well controlled, but unknown perturbations make it
%   drift laterally. A bootstrap (SIR) particle filter estimates the 2D
%   position by matching the depth measurements against the map.
%
% Inputs
%   data/map.asc : GEBCO bathymetry grid (496 x 700, depth in metres).
%                  Grid step: 30 arc-seconds (half a nautical mile,
%                  926 m, along a meridian). Source:
%                  http://www.gebco.net/data_and_products/gridded_bathymetry_data/
%
% Outputs
%   Figure 1 : bathymetric contour map with the true trajectory (black),
%              the current true position (black dot), the particle cloud
%              and the 1-sigma covariance ellipse of the particles (red).
%   Figure 2 : position estimation error (weighted particle mean - true
%              position).
%   Figures 3-5 (only when runStudies = true): discussion studies
%              D1 (resampling or not), D2/D3 (number of particles, run
%              time) and D5 (starting point).
%   Workspace: x (true trajectory), y (measurements), xxu (particles at
%              every time step), xest (weighted particle-mean estimate),
%              pfOut (all outputs of the main run), studies (study results).
%
% How to run
%   Open this file in MATLAB and press Run (or type
%   terrain_navigation_particle_filter in the Command Window). No toolbox is
%   required. The main options are in Section 0, the tuning parameters in
%   Section 2. With runStudies = false (default) only the animated main
%   run is executed.
%
% Santo Mancuso, Vincenzo Cavalieri - ISAE-SUPAERO, 2022

%% Section 0 - Main options
clear; close all; clc;
resamplingMethod = 'multinomial';   % 'multinomial' or 'none' (no resampling: SIS filter)
numSamples = 500;                   % Number of particles
startPoint = [50 200];              % Initial true position [east north] (grid cells)
initOffset = [50; 40];              % Initial guess error (particles start away from the truth)
rngSeed = [];                       % []: new random draw at every run; integer: reproducible run
runStudies = false;                 % true: also run the discussion studies D1, D2/D3, D5 (slower)
studySeed = 1;                      % Base seed of the studies (reproducible results)

%% Section 1 - Load and display the bathymetric map
rootDir = fileparts(fileparts(mfilename('fullpath')));
dataDir = fullfile(rootDir, 'data');

Z = load(fullfile(dataDir, 'map.asc'));
[I, J] = size(Z);               % I rows (north), J columns (east)
figure(1);
contour(Z, 50);
set(gca, 'Nextplot', 'replace');
xlabel('x_1 (east) [grid cells]');
ylabel('x_2 (north) [grid cells]');
title('Terrain-aided navigation - bootstrap particle filter');

%% Section 2 - Parameters
N = 150;                        % Number of time steps
v0 = 1;                         % Speed along x1 (grid cells per step)
Rreal = 10^2;                   % True measurement noise variance (sensor noise)
R = 10*Rreal;                   % Measurement noise variance used by the filter
Qreal = [0.1 0; 0 10];          % True process noise covariance
Q = 10*Qreal;                   % Process noise covariance used by the filter
initVar = [0 0; 0 0];           % Initial variance of the particles
resampleThreshold = 0.90;       % Resample when Neff < threshold*numSamples

% Filter parameters, passed to run_filter
pf.v0 = v0;
pf.Q = Q;
pf.R = R;
pf.initVar = initVar;
pf.initOffset = initOffset;
pf.numSamples = numSamples;
pf.resampleThreshold = resampleThreshold;
pf.resamplingMethod = resamplingMethod;
pf.vectorised = true;           % false: original per-particle interp2 loop and O(N^2) resampling search

%% Section 3 - Generate the true trajectory and the measurements
if ~isempty(rngSeed)
    rng(rngSeed);
end
[x, y] = generate_truth(Z, N, v0, startPoint, Qreal, Rreal);

%% Section 4 - Display of the particle filter
line(x(:,1), x(:,2), 'LineStyle', '-', 'Marker', 'none', 'Color', 'black'); % full true trajectory
hplot.hxpos = line(0, 0, 'LineStyle', 'none', ...
    'Marker', 'o', 'MarkerSize', 7, 'MarkerEdgeColor', 'black', 'MarkerFaceColor', 'black'); % current true position
hplot.hxu = line(0, 0, 'LineStyle', 'none', 'Marker', 'o');     % particles
hplot.hxell = line(0, 0, 'LineStyle', '-', 'Marker', 'none');   % covariance ellipse

annotationText = sprintf('%d particles, R = %g R_{real}, Q = %g Q_{real}, resampling: %s', ...
    numSamples, R/Rreal, Q(1,1)/Qreal(1,1), resamplingMethod);
annotation('textbox', [.3 .1 .5 .5], 'String', annotationText, 'FitBoxToText', 'on');
xlim(startPoint(1) + [-20, 180]);     % [30, 230] for the default start
ylim(startPoint(2) + [-200, 200]);    % [0, 400] for the default start

%% Section 5 - Particle filter: prediction, weighting, resampling
% (see the local function run_filter at the end of the file)
pfOut = run_filter(Z, x, y, pf, hplot);
xxu = pfOut.xxu;
xest = pfOut.xest;

%% Section 6 - Estimation error
err = pfOut.err;
figure(2);
plot(1:N, err(:,1), 1:N, err(:,2), 1:N, pfOut.errNorm, 'k');
grid on;
xlabel('time step');
ylabel('error [grid cells]');
legend('east error', 'north error', 'position error norm');
title('Particle filter position error (weighted particle mean - truth)');
fprintf('Final position error: %.2f grid cells (1 cell = 30 arc-seconds)\n', ...
    pfOut.finalErr);
fprintf('Position RMSE: %.2f cells over the whole run, %.2f cells over the second half\n', ...
    pfOut.rmse, pfOut.rmseLastHalf);
fprintf('Resampling steps: %d of %d, filter run time: %.2f s (including the animation)\n', ...
    pfOut.numResampling, N-1, pfOut.runTime);

%% Section 7 - Discussion studies (optional, runStudies = true)
% All the studies run without display. Every configuration uses the same
% true trajectories and the same random seeds, so the differences come
% from the parameter under study and not from the random draw.
studies = struct();
if runStudies
    fprintf('\nRunning the discussion studies (no display)...\n');
    pfStudy = pf;

    % ---------------------------------------------------------------------
    % D1 - Does the standard algorithm (no resampling) work?
    % Same trajectory, same particle noise, with and without resampling.
    rng(studySeed);
    [xS, yS] = generate_truth(Z, N, v0, startPoint, Qreal, Rreal);
    methodsD1 = {'multinomial', 'none'};
    resD1 = cell(1, numel(methodsD1));
    for i = 1:numel(methodsD1)
        p = pfStudy;
        p.resamplingMethod = methodsD1{i};
        rng(studySeed + 1000);              % same particle noise for both runs
        resD1{i} = run_filter(Z, xS, yS, p, []);
    end
    studies.D1.methods = methodsD1;
    studies.D1.results = resD1;

    fprintf('\nD1 - resampling or not (%d particles)\n', pfStudy.numSamples);
    for i = 1:numel(methodsD1)
        fprintf('  %-12s final error = %7.2f cells, RMSE (2nd half) = %7.2f cells, mean Neff = %7.1f, final Neff = %7.1f\n', ...
            methodsD1{i}, resD1{i}.finalErr, resD1{i}.rmseLastHalf, ...
            mean(resD1{i}.neff), resD1{i}.neff(end));
    end

    figure(3);
    set(gcf, 'Name', 'D1 - resampling or not', 'NumberTitle', 'off');
    subplot(2,1,1);
    plot(1:N, resD1{1}.errNorm, 'b', 1:N, resD1{2}.errNorm, 'r');
    grid on;
    ylabel('position error [cells]');
    legend({'multinomial resampling', 'no resampling'}, 'Location', 'best');
    title('D1: position error norm');
    subplot(2,1,2);
    semilogy(1:N, resD1{1}.neff, 'b', 1:N, resD1{2}.neff, 'r', ...
        [1 N], resampleThreshold*pfStudy.numSamples*[1 1], 'k--');
    grid on;
    xlabel('time step');
    ylabel('N_{eff}');
    legend({'multinomial resampling', 'no resampling', 'resampling threshold'}, 'Location', 'best');
    title('D1: effective sample size (after weighting, before resampling)');

    % ---------------------------------------------------------------------
    % D2/D3 - Number of particles: accuracy and run time
    numSamplesList = [100 300 1000 3000];
    nRep = 5;                       % repetitions (different trajectories) per value
    xRep = cell(1, nRep);
    yRep = cell(1, nRep);
    for r = 1:nRep
        rng(studySeed + r);
        [xRep{r}, yRep{r}] = generate_truth(Z, N, v0, startPoint, Qreal, Rreal);
    end
    nNs = numel(numSamplesList);
    rmseNs = zeros(nNs, nRep);
    finalNs = zeros(nNs, nRep);
    timeNs = zeros(nNs, nRep);
    timeLoop = zeros(nNs, 1);       % original (loop) implementation, first repetition only
    maxDiffLoop = zeros(nNs, 1);    % check: loop and vectorised versions give the same estimate
    for iN = 1:nNs
        p = pfStudy;
        p.numSamples = numSamplesList(iN);
        for r = 1:nRep
            rng(studySeed + 1000 + r);
            res = run_filter(Z, xRep{r}, yRep{r}, p, []);
            rmseNs(iN, r) = res.rmseLastHalf;
            finalNs(iN, r) = res.finalErr;
            timeNs(iN, r) = res.runTime;
            if r == 1
                pLoop = p;
                pLoop.vectorised = false;
                rng(studySeed + 1000 + r);  % same draws as the vectorised run
                resLoop = run_filter(Z, xRep{r}, yRep{r}, pLoop, []);
                timeLoop(iN) = resLoop.runTime;
                maxDiffLoop(iN) = max(abs(resLoop.xest(:) - res.xest(:)));
            end
        end
    end
    studies.D23.numSamplesList = numSamplesList;
    studies.D23.rmseLastHalf = rmseNs;
    studies.D23.finalErr = finalNs;
    studies.D23.runTime = timeNs;
    studies.D23.runTimeLoop = timeLoop;
    studies.D23.maxDiffLoop = maxDiffLoop;

    fprintf('\nD2/D3 - number of particles (%d repetitions, run time without display)\n', nRep);
    fprintf('  %8s %16s %16s %14s %14s %14s\n', 'Np', 'RMSE 2nd half', 'final error', 'time vect. [s]', 'time loop [s]', 'max |diff|');
    for iN = 1:nNs
        fprintf('  %8d %10.2f +/- %4.2f %10.2f +/- %4.2f %14.3f %14.3f %14.2e\n', ...
            numSamplesList(iN), mean(rmseNs(iN,:)), std(rmseNs(iN,:)), ...
            mean(finalNs(iN,:)), std(finalNs(iN,:)), mean(timeNs(iN,:)), ...
            timeLoop(iN), maxDiffLoop(iN));
    end

    figure(4);
    set(gcf, 'Name', 'D2/D3 - number of particles', 'NumberTitle', 'off');
    subplot(1,2,1);
    semilogx(numSamplesList, rmseNs, 'o', 'Color', [0.6 0.6 0.6]);
    hold on;
    semilogx(numSamplesList, mean(rmseNs, 2), 'b-s', 'LineWidth', 2);
    hold off;
    grid on;
    xlabel('number of particles N_p');
    ylabel('position RMSE, 2nd half of the run [cells]');
    title('D2: accuracy vs. N_p (dots: repetitions)');
    subplot(1,2,2);
    loglog(numSamplesList, mean(timeNs, 2), 'b-s', numSamplesList, timeLoop, 'r-o');
    grid on;
    xlabel('number of particles N_p');
    ylabel('run time [s]');
    legend({'vectorised', 'per-particle loop (original)'}, 'Location', 'northwest');
    title('D3: run time vs. N_p');

    % ---------------------------------------------------------------------
    % D5 - Starting point
    % Chosen from the map roughness (mean depth-gradient norm along a
    % 200 x 90 cell band east of the start): the default start, a start on
    % the flat abyssal plain (gentle slopes) and a start on rough terrain
    % (steep slopes and sea mounts). None of the bands contains land.
    startsD5 = [50 200; 150 300; 430 230];
    labelsD5 = {'default (50, 200)', 'flat sea floor (150, 300)', 'rough terrain (430, 230)'};
    nStart = size(startsD5, 1);
    errD5 = zeros(N, nRep, nStart);
    xD5 = cell(1, nStart);
    for s = 1:nStart
        for r = 1:nRep
            rng(studySeed + r);
            [xs, ys] = generate_truth(Z, N, v0, startsD5(s,:), Qreal, Rreal);
            if r == 1
                xD5{s} = xs;
            end
            rng(studySeed + 1000 + r);
            res = run_filter(Z, xs, ys, pfStudy, []);
            errD5(:, r, s) = res.errNorm;
        end
    end
    studies.D5.starts = startsD5;
    studies.D5.labels = labelsD5;
    studies.D5.errNorm = errD5;

    fprintf('\nD5 - starting point (%d particles, %d repetitions)\n', pfStudy.numSamples, nRep);
    for s = 1:nStart
        e = errD5(:, :, s);
        fprintf('  %-28s mean final error = %7.2f cells, mean RMSE (2nd half) = %7.2f cells\n', ...
            labelsD5{s}, mean(e(end, :)), mean(sqrt(mean(e(ceil(N/2):end, :).^2, 1))));
    end

    figure(5);
    set(gcf, 'Name', 'D5 - starting point', 'NumberTitle', 'off');
    cols = {'b', 'r', [0 0.6 0]};
    subplot(1,2,1);
    contour(Z, 50);
    hold on;
    hs = gobjects(1, nStart);
    for s = 1:nStart
        hs(s) = plot(xD5{s}(:,1), xD5{s}(:,2), 'Color', cols{s}, 'LineWidth', 2);
    end
    hold off;
    axis equal tight;
    xlabel('x_1 (east) [grid cells]');
    ylabel('x_2 (north) [grid cells]');
    legend(hs, labelsD5, 'Location', 'southoutside');
    title('D5: true trajectories (first repetition)');
    subplot(1,2,2);
    hold on;
    for s = 1:nStart
        plot(1:N, mean(errD5(:, :, s), 2), 'Color', cols{s}, 'LineWidth', 2);
    end
    hold off;
    grid on;
    xlabel('time step');
    ylabel('position error [cells]');
    legend(labelsD5, 'Location', 'best');
    title(sprintf('D5: mean position error over %d runs', nRep));
end


%% Local functions

function [x, y] = generate_truth(Z, N, v0, startPoint, Qreal, Rreal)
%GENERATE_TRUTH  True trajectory and depth measurements (Section 3 of the lab template).
%   x : N x 2 true positions [east north] in grid cells
%   y : N x 1 measured depths [m]
x = zeros(N, 2);
x(1,:) = startPoint;
% Vehicle kinematics: constant speed east + random perturbations
for t = 2:N
    x(t,:) = x(t-1,:) + [v0 0] + randn(1,2)*sqrt(Qreal);
end
% Low-pass filter the trajectory to smooth it
alpha = 0.01;
b = 1 - alpha;
a = [1 -alpha];
x = filter(b, a, x);

% Measurements: map depth at the true position + Gaussian noise
% (interp2(Z,Xq,Yq) assumes X = 1:J and Y = 1:I; Xq and Yq have the same
% size, so they are evaluated point by point)
v = sqrt(Rreal)*randn(N,1);
y = interp2(Z, x(:,1), x(:,2)) + v;
end


function out = run_filter(Z, x, y, p, hplot)
%RUN_FILTER  Bootstrap particle filter on a given trajectory and measurement set.
%
%   out = run_filter(Z, x, y, p, hplot)
%   Z     : bathymetric map
%   x, y  : true trajectory (N x 2) and depth measurements (N x 1)
%   p     : parameters, fields v0, Q, R, initVar, initOffset, numSamples,
%           resampleThreshold, resamplingMethod ('multinomial' or 'none'),
%           vectorised (true: vectorised interp2 and O(N log N) resampling,
%           false: original per-particle loop and O(N^2) resampling search;
%           both give the same result for the same random draws)
%   hplot : [] (no display) or struct with the line handles hxu, hxpos,
%           hxell of Figure 1 (animated display)
%
%   out   : struct with fields xxu (N x 2 x Np particles), xest (N x 2
%           weighted particle mean), err, errNorm, neff (N x 1 effective
%           sample size after weighting), numResampling, rmse,
%           rmseLastHalf, finalErr, runTime [s]
[I, J] = size(Z);
N = size(x, 1);
numSamples = p.numSamples;
doPlot = ~isempty(hplot);
tStart = tic;

% Initial particles (prior)
xxu = zeros(N, 2, numSamples);  % Particles stored at every time step
xu = sqrt(p.initVar)*randn(2, numSamples);
q = ones(1, numSamples)/numSamples;
xu(1,:) = xu(1,:) + (x(1,1) + p.initOffset(1));
xu(2,:) = xu(2,:) + (x(1,2) + p.initOffset(2));
xxu(1,:,:) = xu;
xest = zeros(N, 2);
xest(1,:) = (xu*q')';
neff = zeros(N, 1);
neff(1) = numSamples;
numResampling = 0;

m = zeros(1, numSamples);
for t = 1:N-1

    % Prediction: propagate every particle through the motion model
    xu = xu + [p.v0; 0] + sqrt(p.Q)*randn(2, numSamples);

    % Importance weights: predicted depth for each particle
    if p.vectorised
        m = interp2(Z, xu(1,:), xu(2,:));   % all particles at once (NaN outside the map)
    else
        for k = 1:numSamples
            m(k) = interp2(Z, xu(1,k), xu(2,k));
        end
    end

    % Update: Gaussian likelihood of the measurement taken at step t+1
    q = q.*exp(-1/(2*p.R)*(m - y(t+1)).^2);
    outOfMap = xu(1,:) > J | xu(1,:) < 1 | xu(2,:) > I | xu(2,:) < 1;
    q(outOfMap) = 0;            % Discard particles that left the map
    if sum(q) == 0              % All weights vanished: restart from uniform weights
        q = ones(1, numSamples);
        q(outOfMap) = 0;
    end
    q = q./sum(q);

    % Resampling
    Neff = 1/sum(q.^2);         % Effective sample size
    neff(t+1) = Neff;
    if Neff < p.resampleThreshold*numSamples
        switch p.resamplingMethod
            case 'none'
                xur = xu;
            case 'multinomial'
                if p.vectorised
                    Ind = resampleMultinomialSorted(q);
                else
                    Ind = resampleMultinomial(q);
                end
                xur = xu(:, Ind);
                q = ones(1, numSamples)/numSamples;
                numResampling = numResampling + 1;
            otherwise
                error('Unknown resampling method: %s', p.resamplingMethod);
        end
        xu = xur;
    end

    % Store the particles and the weighted-mean estimate (equal to the
    % plain particle mean right after a resampling, as the weights are
    % then uniform)
    xxu(t+1,:,:) = xu;
    xest(t+1,:) = (xu*q')';

    % Update the display
    if doPlot
        pause(0.001);
        set(hplot.hxu, 'Xdata', reshape(xu(1,:), 1, numSamples), ...
            'Ydata', reshape(xu(2,:), 1, numSamples));
        set(hplot.hxpos, 'Xdata', x(t+1,1), 'Ydata', x(t+1,2));
        % 1-sigma covariance ellipse of the (weighted) particle cloud
        X0 = xu*q';
        dX = xu - X0*ones(1, numSamples);
        M = (dX.*(ones(2,1)*q))*dX';
        [~, S, V] = svd(M);
        a = 0:0.1:2*pi;
        ell0 = [sqrt(S(1,1))*cos(a); sqrt(S(2,2))*sin(a)];
        ell = X0*ones(1, length(a)) + V*ell0;     % principal axes are the columns of V
        set(hplot.hxell, 'Xdata', ell(1,:), 'Ydata', ell(2,:), 'LineWidth', 2, 'Color', 'r');
    end
end

out.runTime = toc(tStart);
out.xxu = xxu;
out.xest = xest;
out.err = xest - x;
out.errNorm = sqrt(sum(out.err.^2, 2));
out.neff = neff;
out.numResampling = numResampling;
out.rmse = sqrt(mean(out.errNorm.^2));
out.rmseLastHalf = sqrt(mean(out.errNorm(ceil(N/2):end).^2));
out.finalErr = out.errNorm(end);
end


function indx = resampleMultinomial(w)
%RESAMPLEMULTINOMIAL  Multinomial resampling (original version, O(M^2) search).
%   indx = resampleMultinomial(w) draws length(w) indices with replacement,
%   index j being drawn with probability w(j) (w must sum to 1).
M = length(w);
Q = cumsum(w);
Q(M) = 1;                       % Guard against round-off
indx = zeros(1, M);
for i = 1:M
    sampl = rand(1,1);          % Uniform sample in [0,1]
    j = 1;
    while Q(j) < sampl
        j = j + 1;
    end
    indx(i) = j;
end
end


function indx = resampleMultinomialSorted(w)
%RESAMPLEMULTINOMIALSORTED  Multinomial resampling, O(M log M) version.
%   Same draws and same result as resampleMultinomial: for each uniform
%   sample u, the selected index is the smallest j with cumsum(w)(j) >= u.
%   The M uniform samples are drawn at once (same random stream as M
%   successive rand(1,1) calls), sorted, and the cumulative sum is swept
%   only once, so the search costs O(M) after an O(M log M) sort.
M = length(w);
Q = cumsum(w);
Q(M) = 1;                       % Guard against round-off
u = rand(1, M);                 % Uniform samples in [0,1], in the original order
[us, order] = sort(u);
indx = zeros(1, M);
j = 1;
for i = 1:M
    while Q(j) < us(i)
        j = j + 1;
    end
    indx(order(i)) = j;
end
end
