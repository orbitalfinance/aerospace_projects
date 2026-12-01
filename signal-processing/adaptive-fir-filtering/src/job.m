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
%   (best FIR approximation G*_0 of -F) or adapted on-line (NLMS, LMS or RLS)
%   from the measured residual e_m = e + b_e. Performance index:
%   rho = var(e)/var(y).
%
% PROCESSING CHAIN
%   init_modele    -> simulation, source and duct (channel) parameters
%   init_filtre    -> FIR filter G*_0 (syn_fir_adapte), initial impulse
%                     response and adaptation algorithm
%   specif_simu    -> list of cases to simulate (sigma_be, sigma_bs, mu or
%                     lambda)
%   eval_perf      -> for each case: choix_simu, sim('Simu_FIR'),
%                     lire_logs, ana_sim, plot_sim / plot_rho
%   plot_compare   -> overlay of the runs of a multi-run study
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
%   All studies in sequence, figures saved to figures/ (about 7 min):
%       RUN_ALL = true; SAVE_FIGURES = true; run('src/job.m')
%==========================================================================

% Run options. They can be preset in the base workspace before running
% this script (e.g. RUN_ALL = true; run('src/job.m')).
%   RUN_ALL      : true to run every study of specif_simu in sequence
%   SAVE_FIGURES : true to write every figure as PNG (110 dpi) to FIG_DIR
%   FIG_DIR      : output folder of the figures (default: <project>/figures)
%   CAS_LIST     : explicit list of studies to run (overrides cas/RUN_ALL)
if ~exist('RUN_ALL', 'var'),      RUN_ALL = false;      end
if ~exist('SAVE_FIGURES', 'var'), SAVE_FIGURES = false; end
if ~exist('FIG_DIR', 'var'),      FIG_DIR = '';         end
if ~exist('CAS_LIST', 'var'),     CAS_LIST = [];        end
clearvars -except RUN_ALL SAVE_FIGURES FIG_DIR CAS_LIST
close all; clc;

% Project paths (relative to this file)
src_dir  = fileparts(mfilename('fullpath'));
root_dir = fileparts(src_dir);
addpath(src_dir, fullfile(root_dir, 'lib'), fullfile(root_dir, 'models'));
if isempty(FIG_DIR), FIG_DIR = fullfile(root_dir, 'figures'); end

% Simulink cache and code generation folders outside the repository
% (no slprj/ or *.slxc written next to the sources)
cache_dir = fullfile(tempdir, 'adaptive_fir_cache');
if ~exist(cache_dir, 'dir'), mkdir(cache_dir); end
Simulink.fileGenControl('set', 'CacheFolder', cache_dir, ...
                        'CodeGenFolder', cache_dir, 'createDir', true);

% Study to run (see specif_simu for the full list):
%   1: single run, 2: sweep sigma_bs, 3: sweep mu, 4: sweep sigma_be,
%   5: G*_0 without noise [2.2], 6: G*_0 sweep sigma_bs [2.3],
%   7: G*_0 sweep sigma_bs for several dt [2.3], 8: NLMS without noise [3.1b],
%   9: sweep mu for several sigma_bs [3.2b], 10: sweep sigma_be for several
%   (mu, sigma_bs) [3.2d], 11: sweep mu with a stationary source [3.3],
%   12: LMS single run, 13: LMS sweep mu, 14: NLMS sweep sigma_bs for
%   several dt [3.2c], 15: RLS without noise [4.1], 16: NLMS/LMS/RLS
%   learning curves [4.1], 17: RLS sweep lambda without noise [4.1],
%   18: RLS sweep lambda with noise [4.2], 19: G*_0/NLMS/RLS sweep
%   sigma_bs [4.2], 20: NLMS/RLS sweep sigma_be [4.2], 21: NLMS/RLS
%   tracking with noise [4.2], 22-23: RLS initial matrix P0 [4.1, 4.2],
%   24: NLMS regularisation eps [3.2d]
cas = 3;

if ~isempty(CAS_LIST)
    cas_list = CAS_LIST;
elseif RUN_ALL
    cas_list = 1:specif_simu();         % every study
else
    cas_list = cas;
end

t_all = tic;
dtf_plotted = [];                       % dt factors whose F/G*_0 plot exists
for cas = cas_list
    t_cas = tic;

    % Cases to simulate: one element of spec_list per run of eval_perf
    spec_list  = specif_simu(cas);
    perfo_list = cell(1, numel(spec_list));

    for r = 1:numel(spec_list)
        spec_sim = spec_list(r);
        fprintf('\n=== Study %d, run %d/%d ===\n', cas, r, numel(spec_list));

        % System model (simulation settings, noise source, acoustic duct).
        % "source" and "canal" stay in the base workspace for Simulink.
        [simulation, source, canal] = init_modele(spec_sim);

        % Anti-noise FIR filter. The comparison of F and G*_0 is plotted
        % once for each filter sampling period.
        dtf = spec_sim.dt_factor;
        if isempty(dtf), dtf = 1; end
        flag_fg = ~ismember(dtf, dtf_plotted);
        dtf_plotted = union(dtf_plotted, dtf);
        [filtreRIF] = init_filtre(simulation, canal, double(flag_fg), spec_sim);

        % Performance evaluation through the Simulink model Simu_FIR
        perfo_list{r} = eval_perf(spec_sim, simulation, filtreRIF);
    end

    % Overlay of the runs of a multi-run study
    if numel(spec_list) > 1
        plot_compare(spec_list, perfo_list, sprintf('Study %d', cas));
    end

    if SAVE_FIGURES
        save_figures(FIG_DIR, sprintf('study%02d', cas));
    end
    if numel(cas_list) > 1
        close all;                      % keep memory low in batch mode
    end
    fprintf('=== Study %d done in %.1f s ===\n', cas, toc(t_cas));
end
fprintf('\nTotal run time: %.1f s\n', toc(t_all));
