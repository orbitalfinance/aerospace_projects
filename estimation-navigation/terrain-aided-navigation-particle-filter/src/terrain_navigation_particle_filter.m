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
%   Figure 2 : position estimation error (particle mean - true position).
%   Workspace: x (true trajectory), y (measurements), xxu (particles at
%              every time step), xest (particle-mean estimate).
%
% How to run
%   Open this file in MATLAB and press Run (or type
%   terrain_navigation_particle_filter in the Command Window). No toolbox is
%   required. The tuning parameters are in Section 2.
%
% Santo Mancuso, Vincenzo Cavalieri - ISAE-SUPAERO, 2022

%% Section 1 - Load and display the bathymetric map
clear; close all; clc;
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
x(1,1) = 50;                    % Initial true state (east)
x(1,2) = 200;                   % Initial true state (north)
Rreal = 10^2;                   % True measurement noise variance (sensor noise)
R = 10*Rreal;                   % Measurement noise variance used by the filter
Qreal = [0.1 0; 0 10];          % True process noise covariance
Q = 10*Qreal;                   % Process noise covariance used by the filter
initVar = [0 0; 0 0];           % Initial variance of the particles
initOffset = [50; 40];          % Initial guess error (particles start away from the truth)
numSamples = 500;               % Number of particles
resampleThreshold = 0.90;       % Resample when Neff < threshold*numSamples

%% Section 3 - Generate the true trajectory and the measurements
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
% (interp2(Z,Xq,Yq) assumes X = 1:J and Y = 1:I)
v = sqrt(Rreal)*randn(N,1);
y = zeros(N,1);
for t = 1:N
    y(t,1) = interp2(Z, x(t,1), x(t,2)) + v(t,1);
end

%% Section 4 - Initial particles (prior)
xxu = zeros(N, 2, numSamples);  % Particles stored at every time step
xu = sqrt(initVar)*randn(2, numSamples);
q = ones(1, numSamples)/numSamples;
xu(1,:) = xu(1,:) + (x(1,1) + initOffset(1));
xu(2,:) = xu(2,:) + (x(1,2) + initOffset(2));
xxu(1,:,:) = xu;

line(x(:,1), x(:,2), 'LineStyle', '-', 'Marker', 'none', 'Color', 'black'); % full true trajectory
hxpos = line(0, 0, 'LineStyle', 'none', ...
    'Marker', 'o', 'MarkerSize', 7, 'MarkerEdgeColor', 'black', 'MarkerFaceColor', 'black'); % current true position
hxu = line(0, 0, 'LineStyle', 'none', 'Marker', 'o');     % particles
hxell = line(0, 0, 'LineStyle', '-', 'Marker', 'none');   % covariance ellipse

annotationText = sprintf('%d particles, R = %g R_{real}, Q = %g Q_{real}', ...
    numSamples, R/Rreal, Q(1,1)/Qreal(1,1));
annotation('textbox', [.3 .1 .5 .5], 'String', annotationText, 'FitBoxToText', 'on');
xlim([30, 230]);
ylim([0, 400]);

%% Section 5 - Particle filter: prediction, weighting, resampling
m = zeros(1, numSamples);
for t = 1:N-1

    % Prediction: propagate every particle through the motion model
    xu = xu + [v0; 0] + sqrt(Q)*randn(2, numSamples);

    % Importance weights: predicted depth for each particle
    for k = 1:numSamples
        m(k) = interp2(Z, xu(1,k), xu(2,k));
    end

    % Update: Gaussian likelihood of the measurement taken at step t+1
    q = q.*exp(-1/(2*R)*(m - y(t+1)).^2);
    outOfMap = xu(1,:) > J | xu(1,:) < 1 | xu(2,:) > I | xu(2,:) < 1;
    q(outOfMap) = 0;            % Discard particles that left the map
    if sum(q) == 0              % All weights vanished: restart from uniform weights
        q = ones(1, numSamples);
        q(outOfMap) = 0;
    end
    q = q./sum(q);

    % Resampling
    Neff = 1/sum(q.^2);         % Effective sample size
    if Neff < resampleThreshold*numSamples
        method = 'multinomial';
        switch method
            case 'none'
                xur = xu;
            case 'multinomial'
                Ind = resampleMultinomial(q);
                xur = xu(:, Ind);
                q = ones(1, numSamples)/numSamples;
        end
        xu = xur;
    end

    % Store the particles
    xxu(t+1,:,:) = xu;

    % Update the display
    pause(0.001);
    set(hxu, 'Xdata', reshape(xu(1,:), 1, numSamples), ...
        'Ydata', reshape(xu(2,:), 1, numSamples));
    set(hxpos, 'Xdata', x(t+1,1), 'Ydata', x(t+1,2));
    % 1-sigma covariance ellipse of the particle cloud
    X0 = mean(xu, 2);
    M = (xu - X0*ones(1, numSamples))*(xu - X0*ones(1, numSamples))'/numSamples;
    [~, S, V] = svd(M);
    a = 0:0.1:2*pi;
    ell0 = [sqrt(S(1,1))*cos(a); sqrt(S(2,2))*sin(a)];
    ell = X0*ones(1, length(a)) + V*ell0;     % principal axes are the columns of V
    set(hxell, 'Xdata', ell(1,:), 'Ydata', ell(2,:), 'LineWidth', 2, 'Color', 'r');
end

%% Section 6 - Estimation error
xest = squeeze(mean(xxu, 3));   % N x 2 particle-mean estimate
err = xest - x;
figure(2);
plot(1:N, err(:,1), 1:N, err(:,2), 1:N, sqrt(sum(err.^2, 2)), 'k');
grid on;
xlabel('time step');
ylabel('error [grid cells]');
legend('east error', 'north error', 'position error norm');
title('Particle filter position error (particle mean - truth)');
fprintf('Final position error: %.2f grid cells (1 cell = 30 arc-seconds)\n', ...
    norm(err(end,:)));


function indx = resampleMultinomial(w)
%RESAMPLEMULTINOMIAL  Multinomial resampling.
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
