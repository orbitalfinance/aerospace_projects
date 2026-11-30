function eval_perf(spec_sim, simulation, filtreRIF)

% eval_perf(spec_sim, simulation, filtreRIF);
%==========================================================================
% Performance evaluation by simulation of the Simulink model Simu_FIR
%==========================================================================
% spec_sim   : list of cases to simulate (from specif_simu)
% simulation : simulation settings (from init_modele)
% filtreRIF  : adaptive filter settings (from init_filtre)
%
% The model also reads the structures "source" and "canal", which must
% exist in the base workspace (they are created by job.m).
%==========================================================================
fprintf('Performance evaluation\n');

% Number of cases to simulate
Nrho = spec_sim.Nrho;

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

    fprintf('sigbe=%s, sigbs=%s, Algo=%s, mu=%s, rho=%s [dB]\n', ...
        num2str(simu.sigbe, 2), num2str(simu.sigbs, 2), filtreRIF.NomAlgo, ...
        num2str(filtre.mu, 2), num2str(10*log10(perfo(k).rho), 2));
end

% Performance index versus the swept parameter
if simu.flagt(2) == 1
    plot_rho(spec_sim, perfo, simu);
end
