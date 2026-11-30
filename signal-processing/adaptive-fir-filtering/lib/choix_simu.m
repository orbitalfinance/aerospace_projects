function [simu, filtre] = choix_simu(k, spec_sim, simulation, filtreRIF)

% [simu, filtre] = choix_simu(k, spec_sim, simulation, filtreRIF);
%--------------------------------------------------------------------------
% Preparation of the structures used by the simulation of case number k
%--------------------------------------------------------------------------
% The Simulink model uses the structures: simu, canal, source and filtre.
%
% The structures "canal" and "source" are the same for every simulation.
%
% The structure "simulation" is turned into "simu":
%   - measurement noise levels added
%   - text description added
%   - plot flags added
%
% The structure "filtreRIF" is turned into "filtre":
%   - adaptation step mu added
%   - algorithm name removed (strings not supported by Simulink R2015b)
%
% Both "simu" and "filtre" are written to the base workspace, where the
% Simulink model resolves its parameters.
%--------------------------------------------------------------------------

%--------------------------------------------------------------------------
% Read the specifications
%--------------------------------------------------------------------------

% Measurement noises
tab_sigbe = spec_sim.tab_sigbe;
tab_sigbs = spec_sim.tab_sigbs;

% Adaptation step
tab_mu = spec_sim.tab_mu;

% Number of cases to simulate
Nrho = spec_sim.Nrho;
Nbe  = length(spec_sim.tab_sigbe);
Nbs  = length(spec_sim.tab_sigbs);
Nmu  = length(spec_sim.tab_mu);

%--------------------------------------------------------------------------
% Formatting
%--------------------------------------------------------------------------

% Plot selection
if Nrho == 1        % plot the time histories
    flagt(1) = 1;
    flagt(2) = 0;
else                % plot the performance index
    flagt(1) = 0;
    flagt(2) = 1;
end

% Description (for display)
texte = [];
texte = add_text(texte, '\bf FILTER:');
texte = add_text(texte, [...
    '    Nx   = ',num2str(filtreRIF.Nx,3),...
    '    dt   = ',num2str(filtreRIF.dt,3)]);

if length(tab_mu) == 1
    texte = add_text(texte, [...
    '    Algo   = ',filtreRIF.NomAlgo,...
    '    \mu   = [',num2str(tab_mu(1),2),']']);
else
    texte = add_text(texte, [...
    '    Algo   = ',filtreRIF.NomAlgo,...
    '    \mu   = [',num2str(tab_mu(1),2),',',num2str(tab_mu(end),2),']']);
end

if length(tab_sigbe) == 1
    tsbe = ['    \sigma_{be}   = [',num2str(tab_sigbe(1),2),']'];
else
    tsbe = ['    \sigma_{be}   = [',num2str(tab_sigbe(1),2),' - ',num2str(tab_sigbe(end),2),']'];
end
if length(tab_sigbs) == 1
    tsbs = ['    \sigma_{bs}   = [',num2str(tab_sigbs(1),2),']'];
else
    tsbs = ['    \sigma_{bs}   = [',num2str(tab_sigbs(1),2),' - ',num2str(tab_sigbs(end),2),']'];
end
texte = add_text(texte, merge_text(tsbe, tsbs, 'h'));

% Indices to use for simulation number k
kk = 0;
for ie = 1:Nbe
    for is = 1:Nbs
        for im = 1:Nmu
            kk = kk+1;
            if kk == k
                kbe = ie;
                kbs = is;
                kmu = im;
            end
        end
    end
end

%--------------------------------------------------------------------------
% Structure "simu" used by the Simulink model
%--------------------------------------------------------------------------

simu = simulation;

% Standard deviations of the measurement noises
simu.sigbe = tab_sigbe(kbe);
simu.sigbs = tab_sigbs(kbs);

% Description
simu.texte = texte;

% Plot flags
simu.flagt = flagt;

% Pass the parameters to the base workspace
assignin('base', 'simu', simu);

%--------------------------------------------------------------------------
% Structure "filtre" used by the Simulink model
%--------------------------------------------------------------------------

filtre = filtreRIF;

% Adaptation algorithm: number only (name not supported by Simulink R2015b)
filtre = rmfield(filtre, 'NomAlgo');

% Adaptation step
filtre.mu = tab_mu(kmu);

% Pass the parameters to the base workspace
assignin('base', 'filtre', filtre);
