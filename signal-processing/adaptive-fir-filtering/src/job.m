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
%   (best FIR approximation G*_0 of -F) or adapted on-line (NLMS) from the
%   measured residual e_m = e + b_e. Performance index: rho = var(e)/var(y).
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
%   None. Edit init_modele.m, init_filtre.m and the case number passed to
%   specif_simu below to change the study.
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

% System model (simulation settings, noise source, acoustic duct)
[simulation, source, canal] = init_modele;

% Anti-noise FIR filter (G*_0 synthesis is plotted when flagt = 1)
[filtreRIF] = init_filtre(simulation, canal, 1);

% Cases to simulate (1: single run, 2: sweep sigma_bs, 3: sweep mu,
% 4: sweep sigma_be)
[spec_sim] = specif_simu(3);

% Performance evaluation through the Simulink model Simu_FIR
eval_perf(spec_sim, simulation, filtreRIF);
