function mdlFile = build_docking_model(modelDir, pngFile)
%% BUILD_DOCKING_MODEL - Create the Simulink docking model simu_docking.slx
%
% Purpose : Builds programmatically (new_system / add_block / add_line) the
%           Simulink model asked in Section 2.3 of the assignment: docking
%           of the module along the x axis from x = -10 m to x = 0 m in
%           1000 s with the decoupled H-infinity controller
%           K_inf = diag(Kz, Kx).
%             - Reference: x_c(t) = -10 + t/100 for t < 1000 s, then 0
%               (Ramp + Saturation), z_c = 0.
%             - Plant: Clohessy-Wiltshire model (State-Space block A, B, C,
%               D), initial state X1 = [0; -10; 0; 0]. X1 is an
%               equilibrium with u1 = 0, so the absolute model and the
%               variational model have the same matrices.
%             - Controller: Kz and Kx as Transfer Fcn blocks. The synthesis
%               uses lft(P, K), i.e. positive feedback u = K y, so the
%               control law with a reference is u = K_inf (y - y_c).
%             - Logging (To Workspace, timeseries): x_sim, z_sim, phiz_sim,
%               phix_sim, xc_sim.
% Inputs  : modelDir - folder where simu_docking.slx is written
%                      (default: ../models next to this file).
%           pngFile  - optional: PNG file for a picture of the block diagram
%                      (e.g. '../figures/p2_simulink_docking_model.png').
% Outputs : mdlFile  - full path of the saved model.
% Workspace variables used by the model (defined by rendezvous_main.m
% before calling sim): A, B, C, D (plant), X1 (initial state),
%           Kz_num, Kz_den, Kx_num, Kx_den (controller coefficients).
% How to run: build_docking_model();   (called by rendezvous_main.m if the
%           model is missing), or build_docking_model([], 'diagram.png').
% Requires: Simulink. The model only uses basic Simulink blocks, so it can
%           be opened in R2021b or later.

if nargin < 1 || isempty(modelDir)
    modelDir = fullfile(fileparts(fileparts(mfilename('fullpath'))), 'models');
end
if ~exist(modelDir, 'dir'), mkdir(modelDir); end

mdl = 'simu_docking';
mdlFile = fullfile(modelDir, [mdl '.slx']);
if bdIsLoaded(mdl), close_system(mdl, 0); end
if exist(mdlFile, 'file'), delete(mdlFile); end

new_system(mdl);
set_param(mdl, 'Solver', 'ode45', 'StopTime', '1500', ...
          'RelTol', '1e-8', 'AbsTol', '1e-8', 'MaxStep', '0.5', ...
          'SaveTime', 'on', 'TimeSaveName', 'tout', ...
          'SaveOutput', 'off', 'SaveState', 'off', ...
          'SignalLogging', 'off', 'ReturnWorkspaceOutputs', 'on');

% Helper to place a block: [left top width height]
pos = @(x, y, w, h) [x, y, x + w, y + h];

%% Reference x_c(t) = -10 + t/100, saturated at 0 for t >= 1000 s
add_block('simulink/Sources/Ramp', [mdl '/Ramp x_c'], ...
          'slope', '1/100', 'start', '0', 'InitialOutput', '-10', ...
          'Position', pos(30, 60, 40, 30));
add_block('simulink/Discontinuities/Saturation', [mdl '/Saturation x_c <= 0'], ...
          'UpperLimit', '0', 'LowerLimit', '-inf', ...
          'Position', pos(110, 60, 40, 30));
add_block('simulink/Sources/Constant', [mdl '/z_c = 0'], ...
          'Value', '0', 'Position', pos(110, 0, 40, 30));
add_block('simulink/Signal Routing/Mux', [mdl '/Mux y_c'], ...
          'Inputs', '2', 'Position', pos(200, 0, 5, 100));

%% Error e = y - y_c (positive-feedback convention of lft: u = K e)
add_block('simulink/Math Operations/Sum', [mdl '/Sum e = y - y_c'], ...
          'Inputs', '+-', 'IconShape', 'rectangular', ...
          'Position', pos(260, 135, 30, 40));
add_block('simulink/Signal Routing/Demux', [mdl '/Demux e'], ...
          'Outputs', '2', 'Position', pos(330, 130, 5, 50));

%% Decoupled controller K_inf = diag(Kz, Kx)
add_block('simulink/Continuous/Transfer Fcn', [mdl '/Kz'], ...
          'Numerator', 'Kz_num', 'Denominator', 'Kz_den', ...
          'Position', pos(380, 110, 90, 35));
add_block('simulink/Continuous/Transfer Fcn', [mdl '/Kx'], ...
          'Numerator', 'Kx_num', 'Denominator', 'Kx_den', ...
          'Position', pos(380, 170, 90, 35));
add_block('simulink/Signal Routing/Mux', [mdl '/Mux u'], ...
          'Inputs', '2', 'Position', pos(510, 130, 5, 50));

%% Plant: Clohessy-Wiltshire model, u = [phi_z; phi_x], y = [z; x]
add_block('simulink/Continuous/State-Space', [mdl '/CW plant'], ...
          'A', 'A', 'B', 'B', 'C', 'C', 'D', 'D', 'InitialCondition', 'X1', ...
          'Position', pos(560, 135, 90, 40));
add_block('simulink/Signal Routing/Demux', [mdl '/Demux y'], ...
          'Outputs', '2', 'Position', pos(690, 130, 5, 50));
add_block('simulink/Signal Routing/Demux', [mdl '/Demux u'], ...
          'Outputs', '2', 'Position', pos(560, 240, 5, 50));

%% Logging to the workspace (timeseries)
names = {'z_sim', 'x_sim', 'phiz_sim', 'phix_sim', 'xc_sim'};
ypos  = [100, 160, 220, 280, 0];
xpos  = [760, 760, 640, 640, 760];
for k = 1:numel(names)
    add_block('simulink/Sinks/To Workspace', [mdl '/' names{k}], ...
              'VariableName', names{k}, 'SaveFormat', 'Timeseries', ...
              'Position', pos(xpos(k), ypos(k), 70, 30));
end

%% Connections
add_line(mdl, 'Ramp x_c/1', 'Saturation x_c <= 0/1', 'autorouting', 'on');
add_line(mdl, 'z_c = 0/1', 'Mux y_c/1', 'autorouting', 'on');
add_line(mdl, 'Saturation x_c <= 0/1', 'Mux y_c/2', 'autorouting', 'on');
add_line(mdl, 'Saturation x_c <= 0/1', 'xc_sim/1', 'autorouting', 'on');
add_line(mdl, 'Mux y_c/1', 'Sum e = y - y_c/2', 'autorouting', 'on');
add_line(mdl, 'Sum e = y - y_c/1', 'Demux e/1', 'autorouting', 'on');
add_line(mdl, 'Demux e/1', 'Kz/1', 'autorouting', 'on');
add_line(mdl, 'Demux e/2', 'Kx/1', 'autorouting', 'on');
add_line(mdl, 'Kz/1', 'Mux u/1', 'autorouting', 'on');
add_line(mdl, 'Kx/1', 'Mux u/2', 'autorouting', 'on');
add_line(mdl, 'Mux u/1', 'CW plant/1', 'autorouting', 'on');
add_line(mdl, 'Mux u/1', 'Demux u/1', 'autorouting', 'on');
add_line(mdl, 'Demux u/1', 'phiz_sim/1', 'autorouting', 'on');
add_line(mdl, 'Demux u/2', 'phix_sim/1', 'autorouting', 'on');
add_line(mdl, 'CW plant/1', 'Demux y/1', 'autorouting', 'on');
add_line(mdl, 'CW plant/1', 'Sum e = y - y_c/1', 'autorouting', 'on');
add_line(mdl, 'Demux y/1', 'z_sim/1', 'autorouting', 'on');
add_line(mdl, 'Demux y/2', 'x_sim/1', 'autorouting', 'on');

% Save in the R2021b format so that the model opens in R2021b or later:
% save a temporary copy, then export it to the models folder. If the
% export is not possible, the model is saved in the current release format.
tmpDir = tempname;
mkdir(tmpDir);
save_system(mdl, fullfile(tmpDir, [mdl '.slx']));
if nargin >= 2 && ~isempty(pngFile)
    print(['-s' mdl], '-dpng', '-r110', pngFile);
end
try
    Simulink.exportToVersion(mdl, mdlFile, 'R2021B');
catch err
    warning('build_docking_model:export', ...
            'Export to R2021b failed (%s), saving in the current format.', err.message);
    close_system(mdl, 0);
    load_system(fullfile(tmpDir, [mdl '.slx']));
    save_system(mdl, mdlFile);
end
close_system(mdl, 0);
rmdir(tmpDir, 's');
end
