function [spec_sim] = specif_simu(cas)

% [spec_sim] = specif_simu(cas);
%--------------------------------------------------------------------------
% Specification of the cases to simulate
%--------------------------------------------------------------------------
% cas : 1 = single simulation
%       2 = sweep of sigma_bs (source measurement noise std)
%       3 = sweep of mu (adaptation step)
%       4 = sweep of sigma_be (residual measurement noise std)
%
% spec_sim.tab_sigbe : list of sigma_be values
% spec_sim.tab_sigbs : list of sigma_bs values
% spec_sim.tab_mu    : list of adaptation steps mu
% spec_sim.Nrho      : total number of cases (all combinations)
%--------------------------------------------------------------------------

switch cas
    case 1
        %------------------------------------------------------------------
        % Single simulation
        %------------------------------------------------------------------
        spec_sim.tab_sigbe = 0.6;
        spec_sim.tab_sigbs = 0.6;
        spec_sim.tab_mu    = 0.2;

    case 2
        %------------------------------------------------------------------
        % Sweep of sigma_bs = [0, 6.8] (assignment: from 0 to about 2*sigma_s)
        %------------------------------------------------------------------
        spec_sim.tab_sigbe = 0;
        spec_sim.tab_sigbs = linspace(0, 6.8, 20)';
        spec_sim.tab_mu    = 0.1;

    case 3
        %------------------------------------------------------------------
        % Sweep of mu = [0, 2] (NLMS stability range)
        %------------------------------------------------------------------
        spec_sim.tab_sigbe = 0.6;
        spec_sim.tab_sigbs = 0.6;
        spec_sim.tab_mu    = linspace(0, 2, 20)';

    case 4
        %------------------------------------------------------------------
        % Sweep of sigma_be = [0, sigma_bs]
        %------------------------------------------------------------------
        spec_sim.tab_sigbs = 0.6;
        spec_sim.tab_sigbe = linspace(0, spec_sim.tab_sigbs, 20)';
        spec_sim.tab_mu    = 0.1;

    otherwise
        error('specif_simu: case %d is not defined.', cas);
end

% Total number of cases
spec_sim.Nrho = length(spec_sim.tab_sigbe) ...
              * length(spec_sim.tab_sigbs) ...
              * length(spec_sim.tab_mu);
