function [perfo, tab_rhodB] = eval_perf(spec_sim, simulation, filtreRIF)

% [perfo, tab_rhodB] = eval_perf(spec_sim, simulation, filtreRIF);
%==========================================================================
% Performance evaluation by simulation of the Simulink model Simu_FIR
%==========================================================================
% spec_sim   : list of cases to simulate (from specif_simu)
% simulation : simulation settings (from init_modele)
% filtreRIF  : adaptive filter settings (from init_filtre)
%
% perfo      : performance of each case (from ana_sim)
% tab_rhodB  : rho of each case in dB (column vector)
%
% The model also reads the structures "source" and "canal", which must
% exist in the base workspace (they are created by job.m).
%==========================================================================
fprintf('Performance evaluation\n');

% Number of cases to simulate
Nrho = spec_sim.Nrho;

% Fast restart: the model is compiled once per call (the filter length and
% sampling period are the same for all the cases of one call)
load_system('Simu_FIR');
set_param('Simu_FIR', 'FastRestart', 'on');
cleanup = onCleanup(@() set_param('Simu_FIR', 'FastRestart', 'off'));

%--------------------------------------------------------------------------
% Loop over the simulation cases
%--------------------------------------------------------------------------
for k = 1:Nrho

    fprintf('Simulation %d/%d: ', k, Nrho);

    % Set up the structures "simu" and "filtre" used by the model
    % (written to the base workspace by choix_simu)
    [simu, filtre] = choix_simu(k, spec_sim, simulation, filtreRIF);

    % Simulation (logged signals returned in logsout)
    simOut  = sim('Simu_FIR', 'ReturnWorkspaceOutputs', 'on');
    logsout = simOut.get('logsout');
    res_sim(k) = lire_logs(logsout); %#ok<AGROW>

    % Performance analysis
    perfo(k) = ana_sim(res_sim(k)); %#ok<AGROW>

    % Time histories (single-case study only)
    if simu.flagt(1) == 1
        plot_sim(res_sim(k), simu, perfo(k));
    end

    if strcmp(filtreRIF.NomAlgo, 'RLS'), nom_mu = 'lambda'; else, nom_mu = 'mu'; end
    fprintf('sigbe=%.3g, sigbs=%.3g, Algo=%s, %s=%.4g, rho=%.2f dB (last 20%%: %.2f dB)\n', ...
        simu.sigbe, simu.sigbs, filtreRIF.NomAlgo, nom_mu, filtre.mu, ...
        10*log10(perfo(k).rho), 10*log10(perfo(k).rho_end));
    if Nrho == 1
        sg = perfo(k).sig;
        fprintf(['  std: sigma_s=%.3f sigma_y=%.3f sigma_e=%.3f sigma_sm=%.3f ', ...
                 'sigma_em=%.3f sigma_u=%.3f (Nx=%d, dt=%.4f s)\n'], sg.s, sg.y, sg.e, ...
                 sg.sm, sg.em, sg.u, filtreRIF.Nx, filtreRIF.dt);
        % Final filter compared with G*_0
        thf = res_sim(k).tab_riG.values(end, :)';
        g0  = filtreRIF.riG_opt;
        fprintf('  final ||theta|| = %.3f, ||G*_0|| = %.3f, ||theta - G*_0||/||G*_0|| = %.2f\n', ...
                norm(thf), norm(g0), norm(thf - g0)/norm(g0));
    end
end
tab_rhodB = 10*log10([perfo.rho]');

% Performance index versus the swept parameter
if simu.flagt(2) == 1
    plot_rho(spec_sim, perfo, simu);
end
