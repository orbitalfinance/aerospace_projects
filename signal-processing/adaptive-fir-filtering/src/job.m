%==========================================================================
% JOB  Adaptive FIR filtering for active acoustic noise cancellation
%==========================================================================
% ISAE-SUPAERO - Modelling course, lab "Adaptive filtering: study of an
% anti-noise system" (Ph. Mouyon, ONERA), 2022-2023.
% Authors: Santo Mancuso, Vincenzo Cavalieri.
%
% PURPOSE
%   Main script. A narrow-band acoustic noise s propagates through a duct
%   (transfer F) and produces the transmitted noise y. An FIR filter G,
%   driven by the measured source s_m = s + b_s, generates the anti-noise u
%   so that the residual noise e = y + u is minimised. G is either fixed
%   (best FIR approximation G*_0 of -F) or adapted on-line (NLMS or LMS)
%   from the measured residual e_m = e + b_e. Performance index:
%   rho = var(e)/var(y).
%
% PROCESSING CHAIN
%   init_modele    -> simulation, source and duct (channel) parameters
%   init_filtre    -> FIR filter G*_0 (syn_fir_adapte), initial impulse
%                     response and adaptation algorithm
%   specif_simu    -> list of cases to simulate (sigma_be, sigma_bs, mu)
%   eval_perf      -> for each case: choix_simu, sim('Simu_FIR'),
%                     lire_logs, ana_sim, plot_sim / plot_rho
%
% INPUTS
%   None. Set the study number "cas" below. Defaults (algorithm, initial
%   filter, source sweep) are in init_filtre.m and init_modele.m; the
%   studies of specif_simu can override them.
%
% OUTPUTS
%   Figures (Bode/impulse/step comparison of F and G*_0, time histories or
%   rho versus the swept parameter) and a console summary of rho [dB] for
%   each simulated case.
%
% HOW TO RUN
%   From MATLAB (R2021b or later), with Simulink and the Control System
%   Toolbox installed:
%       run('src/job.m')        % from the project root, or
%       job                     % from inside src/
%==========================================================================

clear; close all; clc;

% Project paths (relative to this file)
src_dir  = fileparts(mfilename('fullpath'));
root_dir = fileparts(src_dir);
addpath(src_dir, fullfile(root_dir, 'lib'), fullfile(root_dir, 'models'));

% Study to run (see specif_simu for the full list):
%   1: single run, 2: sweep sigma_bs, 3: sweep mu, 4: sweep sigma_be,
%   5: G*_0 without noise [2.2], 6: G*_0 sweep sigma_bs [2.3],
%   7: G*_0 sweep sigma_bs for several dt [2.3], 8: NLMS without noise [3.1b],
%   9: sweep mu for several sigma_bs [3.2b], 10: sweep sigma_be for several
%   (mu, sigma_bs) [3.2d], 11: sweep mu with a stationary source [3.3],
%   12: LMS single run, 13: LMS sweep mu, 14: NLMS sweep sigma_bs for
%   several dt [3.2c]
cas = 3;

% Cases to simulate: one element of spec_list per run of eval_perf
spec_list = specif_simu(cas);

prev_dtf = NaN;
for r = 1:numel(spec_list)
    spec_sim = spec_list(r);
    fprintf('\n=== Study %d, run %d/%d ===\n', cas, r, numel(spec_list));

    % System model (simulation settings, noise source, acoustic duct).
    % "source" and "canal" stay in the base workspace for Simulink.
    [simulation, source, canal] = init_modele(spec_sim);

    % Anti-noise FIR filter. The comparison of F and G*_0 is plotted for
    % the first run and whenever the filter sampling period changes.
    dtf = spec_sim.dt_factor;
    if isempty(dtf), dtf = 1; end
    [filtreRIF] = init_filtre(simulation, canal, double(dtf ~= prev_dtf), spec_sim);
    prev_dtf = dtf;

    % Performance evaluation through the Simulink model Simu_FIR
    eval_perf(spec_sim, simulation, filtreRIF);
end
