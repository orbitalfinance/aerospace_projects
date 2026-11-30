function [spec_sim] = specif_simu(cas)

% [spec_sim] = specif_simu(cas);
%--------------------------------------------------------------------------
% Specification of the cases to simulate
%--------------------------------------------------------------------------
% cas : study number (section of the assignment in brackets)
%    1 = single simulation, NLMS
%    2 = sweep of sigma_bs (source measurement noise std), NLMS
%    3 = sweep of mu (adaptation step), NLMS, sigma_bs = sigma_be = 0.6
%    4 = sweep of sigma_be from 0 to sigma_s, NLMS
%    5 = [2.2]  fixed filter G*_0, no measurement noise (single run)
%    6 = [2.3]  fixed filter G*_0, sweep of sigma_bs from 0 to 2*sigma_s,
%               sigma_be = 0
%    7 = [2.3]  same as 6 for several filter sampling periods
%               (dt factor 1, 2 and 4: one run per factor)
%    8 = [3.1b] NLMS from zero, no measurement noise (single run)
%    9 = [3.2b] NLMS, sweep of mu with sigma_be = 0, one run for each
%               sigma_bs in {0, sigma_s/2, sigma_s}
%   10 = [3.2d] NLMS, sweep of sigma_be from 0 to sigma_s, one run for
%               each (mu, sigma_bs) pair
%   11 = [3.3]  NLMS, sweep of mu, stationary source (w1 = wi), to be
%               compared with case 3 (non-stationary 1 -> 5 rad/s source)
%   12 = LMS from zero, no measurement noise (single run)
%   13 = LMS, sweep of mu, sigma_bs = sigma_be = 0.6
%   14 = [3.2c] NLMS, sweep of sigma_bs from 0 to sigma_s, sigma_be = 0,
%               for several filter sampling periods (dt factor 1, 2, 4)
%
% spec_sim is a 1 x R struct array: one element per run of eval_perf
% (plot_rho handles a single swept parameter, so studies with a second
% parameter are split into several runs). Fields of each element:
%   tab_sigbe  : list of sigma_be values
%   tab_sigbs  : list of sigma_bs values
%   tab_mu     : list of adaptation steps mu
%   algo       : adaptation algorithm 'sans', 'NLMS', 'LMS' ('' = default
%                of init_filtre)
%   init       : initial impulse response 'zero' or 'G_0*' ('' = default)
%   stationary : true for a stationary source (wf = wi), false for the
%                1 -> 5 rad/s ramp, [] = default of init_modele
%   dt_factor  : filter sampling period = dt_factor * simulation.dt
%                (positive integer, [] = 1)
%   Nrho       : total number of cases of the run (all combinations)
%--------------------------------------------------------------------------

% Approximate standard deviation of the source s. Value implied by the
% original sigma_bs sweep (0 to 6.8 = about 2*sigma_s); check it against
% the sigma_s printed by ana_sim (single-run text box) and update if needed.
% Caution: b_s and b_e come from Band-Limited White Noise blocks with
% "Noise power" = sigma^2 and sample time filtre.dt, so the actual standard
% deviation of b_s is sigma_bs/sqrt(filtre.dt). Compare sigma_sm with
% sigma_s (both printed by ana_sim) to know the real noise-to-source ratio.
sig_s = 3.4;

switch cas
    case 1
        %------------------------------------------------------------------
        % Single simulation
        %------------------------------------------------------------------
        spec_sim = new_spec(0.6, 0.6, 0.2, '', '', [], []);

    case 2
        %------------------------------------------------------------------
        % Sweep of sigma_bs = [0, 2*sigma_s] (about [0, 6.8])
        %------------------------------------------------------------------
        spec_sim = new_spec(0, linspace(0, 2*sig_s, 20)', 0.1, '', '', [], []);

    case 3
        %------------------------------------------------------------------
        % Sweep of mu = [0, 2] (NLMS stability range)
        %------------------------------------------------------------------
        spec_sim = new_spec(0.6, 0.6, linspace(0, 2, 20)', '', '', [], []);

    case 4
        %------------------------------------------------------------------
        % Sweep of sigma_be = [0, sigma_s] (assignment 3.2d)
        %------------------------------------------------------------------
        spec_sim = new_spec(linspace(0, sig_s, 20)', 0.6, 0.1, '', '', [], []);

    case 5
        %------------------------------------------------------------------
        % [2.2] Fixed G*_0, no measurement noise
        %------------------------------------------------------------------
        spec_sim = new_spec(0, 0, 0, 'sans', 'G_0*', [], []);

    case 6
        %------------------------------------------------------------------
        % [2.3] Fixed G*_0, sweep of sigma_bs = [0, 2*sigma_s], sigma_be = 0
        %------------------------------------------------------------------
        spec_sim = new_spec(0, linspace(0, 2*sig_s, 20)', 0, 'sans', 'G_0*', [], []);

    case 7
        %------------------------------------------------------------------
        % [2.3] Influence of the filter sampling period on G*_0
        %------------------------------------------------------------------
        tab_dtf = [1 2 4];
        for r = 1:length(tab_dtf)
            spec_sim(r) = new_spec(0, linspace(0, 2*sig_s, 10)', 0, ...
                                   'sans', 'G_0*', [], tab_dtf(r)); %#ok<AGROW>
        end

    case 8
        %------------------------------------------------------------------
        % [3.1b] NLMS from zero, sigma_bs = sigma_be = 0
        %------------------------------------------------------------------
        spec_sim = new_spec(0, 0, 0.1, 'NLMS', 'zero', [], []);

    case 9
        %------------------------------------------------------------------
        % [3.2b] Sweep of mu with sigma_be = 0, for several sigma_bs
        %------------------------------------------------------------------
        tab_sbs = [0 sig_s/2 sig_s];
        for r = 1:length(tab_sbs)
            spec_sim(r) = new_spec(0, tab_sbs(r), linspace(0, 2, 20)', ...
                                   'NLMS', 'zero', [], []); %#ok<AGROW>
        end

    case 10
        %------------------------------------------------------------------
        % [3.2d] Sweep of sigma_be = [0, sigma_s] for several (mu, sigma_bs)
        %------------------------------------------------------------------
        tab_pairs = [0.05 0;  0.5 0;  0.05 0.6;  0.5 0.6];   % [mu sigma_bs]
        for r = 1:size(tab_pairs, 1)
            spec_sim(r) = new_spec(linspace(0, sig_s, 20)', tab_pairs(r,2), ...
                                   tab_pairs(r,1), 'NLMS', 'zero', [], []); %#ok<AGROW>
        end

    case 11
        %------------------------------------------------------------------
        % [3.3] Sweep of mu, stationary source (compare with case 3)
        %------------------------------------------------------------------
        spec_sim = new_spec(0.6, 0.6, linspace(0, 2, 20)', 'NLMS', 'zero', true, []);

    case 12
        %------------------------------------------------------------------
        % LMS from zero, sigma_bs = sigma_be = 0. The LMS step is not
        % normalised: it must stay below about 2/(Nx*sigma_sm^2), which is of
        % the order of 1e-3 for sigma_sm of about 3.4 and Nx of about 100
        % (Nx is printed in the figure text box). The value below is
        % indicative: an NLMS step mu_N corresponds to mu = mu_N/(Nx*sigma_sm^2).
        %------------------------------------------------------------------
        spec_sim = new_spec(0, 0, 1e-4, 'LMS', 'zero', [], []);

    case 13
        %------------------------------------------------------------------
        % LMS, sweep of mu (indicative range, see case 12)
        %------------------------------------------------------------------
        spec_sim = new_spec(0.6, 0.6, linspace(0, 1e-3, 20)', 'LMS', 'zero', [], []);

    case 14
        %------------------------------------------------------------------
        % [3.2c] NLMS: influence of the filter sampling period
        %------------------------------------------------------------------
        tab_dtf = [1 2 4];
        for r = 1:length(tab_dtf)
            spec_sim(r) = new_spec(0, linspace(0, sig_s, 10)', 0.1, ...
                                   'NLMS', 'zero', [], tab_dtf(r)); %#ok<AGROW>
        end

    otherwise
        error('specif_simu: case %d is not defined.', cas);
end

end

%--------------------------------------------------------------------------
function s = new_spec(tab_sigbe, tab_sigbs, tab_mu, algo, init, stationary, dt_factor)
% Builds one run specification (always the same field order, so that the
% elements can be stored in a struct array)
s.tab_sigbe  = tab_sigbe;
s.tab_sigbs  = tab_sigbs;
s.tab_mu     = tab_mu;
s.algo       = algo;
s.init       = init;
s.stationary = stationary;
s.dt_factor  = dt_factor;

% Total number of cases
s.Nrho = length(tab_sigbe) * length(tab_sigbs) * length(tab_mu);
end
