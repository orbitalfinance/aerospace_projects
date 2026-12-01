function [spec_sim] = specif_simu(cas)

% [spec_sim] = specif_simu(cas);
%--------------------------------------------------------------------------
% Specification of the cases to simulate
%--------------------------------------------------------------------------
% cas : study number (section of the assignment in brackets)
%    1 = single simulation, NLMS (mu = 0.2, sigma_bs = sigma_be = 0.6)
%    2 = [3.2a] NLMS, sweep of sigma_bs from 0 to 2*sigma_s, sigma_be = 0
%    3 = [3.3b] NLMS, sweep of mu in [0, 2], sigma_bs = sigma_be = 0.6,
%               non-stationary source
%    4 = [3.2d] NLMS, sweep of sigma_be from 0 to sigma_s, sigma_bs = 0.6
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
%   11 = [3.3]  NLMS, sweep of mu, stationary versus non-stationary source
%   12 = LMS from zero, no measurement noise (single run)
%   13 = LMS, sweep of mu, sigma_bs = sigma_be = 0.6
%   14 = [3.2c] NLMS, sweep of sigma_bs from 0 to sigma_s, sigma_be = 0,
%               for several filter sampling periods (dt factor 1, 2, 4)
%   15 = [4.1]  RLS (lambda = 0.99), stationary source, no noise
%   16 = [4.1]  learning curves of NLMS, LMS and RLS, stationary source,
%               no noise
%   17 = [4.1]  RLS, sweep of lambda without noise, stationary and
%               non-stationary source
%   18 = [4.2]  RLS, sweep of lambda, sigma_bs = sigma_be = 0.6,
%               stationary and non-stationary source
%   19 = [4.2]  G*_0, NLMS and RLS, sweep of sigma_bs from 0 to 2*sigma_s
%   20 = [4.2]  NLMS and RLS, sweep of sigma_be from 0 to sigma_s
%   21 = [4.2]  NLMS and RLS learning curves, non-stationary source with
%               noise (sigma_bs = sigma_be = 0.6)
%   22 = [4.1]  RLS, influence of P(0) = P0*I, no noise (learning curves)
%   23 = [4.2]  RLS, influence of P0 with noise (learning curves)
%   24 = [3.2d] NLMS, sweep of sigma_be for several regularisations eps
%
% spec_sim is a 1 x R struct array: one element per run of eval_perf
% (plot_rho handles a single swept parameter, so studies with a second
% parameter are split into several runs, overlaid by plot_compare).
% Fields of each element:
%   tab_sigbe  : list of sigma_be values
%   tab_sigbs  : list of sigma_bs values
%   tab_mu     : list of adaptation steps mu (NLMS, LMS) or of forgetting
%                factors lambda (RLS)
%   algo       : adaptation algorithm 'sans', 'NLMS', 'LMS', 'RLS'
%                ('' = default of init_filtre)
%   init       : initial impulse response 'zero' or 'G_0*' ('' = default)
%   stationary : true for a stationary source (wf = wi), false for the
%                1 -> 5 rad/s ramp, [] = default of init_modele
%   dt_factor  : filter sampling period = dt_factor * simulation.dt
%                (positive integer, [] = 1)
%   P0         : RLS initial matrix P(0) = P0*eye(Nx) ([] = default of
%                init_filtre)
%   eps        : NLMS regularisation, step mu/(phi'*phi + eps) ([] =
%                default of init_filtre)
%   label      : legend of the run (multi-run studies)
%   Nrho       : total number of cases of the run (all combinations)
%--------------------------------------------------------------------------

% Standard deviation of the source s, as printed by the single-run studies
% (eval_perf / ana_sim): 8.19 for the default non-stationary source
% (w1 = 1 -> 5 rad/s) and 3.41 for the stationary source (w1 = 1 rad/s).
% The measurement noise blocks of Simu_FIR are scaled so that sigma_bs and
% sigma_be are the actual standard deviations of b_s and b_e, whatever the
% filter sampling period.
sig_s      = 8.2;       % non-stationary source (default)
sig_s_stat = 3.4;       % stationary source

% Sweep sizes (kept small so that all the studies run in a few minutes)
Np          = 11;                               % points per noise sweep
tab_mu_nlms = [0.01 0.02 0.05 0.1 0.2 0.4 0.7 1 1.4 1.8 1.95]';  % NLMS steps
tab_lambda  = [0.9 0.95 0.97 0.98 0.99 0.995 0.998 0.999 1]';   % RLS factors

% LMS step equivalent to the NLMS step mu_N = 0.1: mu = mu_N/(Nx*sigma_sm^2)
% (Nx = 103 taps at the nominal sampling period, printed by eval_perf)
Nx0        = 103;
mu_lms_eq  = 0.1/(Nx0*sig_s^2);        % non-stationary source
mu_lms_st  = 0.1/(Nx0*sig_s_stat^2);   % stationary source

% Number of studies (call without argument)
if nargin == 0
    spec_sim = 24;
    return
end

switch cas
    case 1
        %------------------------------------------------------------------
        % Single simulation
        %------------------------------------------------------------------
        spec_sim = new_spec(0.6, 0.6, 0.2, '', '', [], []);

    case 2
        %------------------------------------------------------------------
        % [3.2a] NLMS, sweep of sigma_bs = [0, 2*sigma_s], sigma_be = 0
        % (same range as the fixed filter G*_0 of case 6, for comparison)
        %------------------------------------------------------------------
        spec_sim = new_spec(0, linspace(0, 2*sig_s, Np)', 0.1, 'NLMS', 'zero', [], []);

    case 3
        %------------------------------------------------------------------
        % [3.3b] NLMS, sweep of mu = [0, 2] (stability range),
        % sigma_bs = sigma_be = 0.6, non-stationary source
        %------------------------------------------------------------------
        spec_sim = new_spec(0.6, 0.6, tab_mu_nlms, 'NLMS', 'zero', false, []);

    case 4
        %------------------------------------------------------------------
        % [3.2d] NLMS, sweep of sigma_be = [0, sigma_s], sigma_bs = 0.6
        %------------------------------------------------------------------
        spec_sim = new_spec(linspace(0, sig_s, Np)', 0.6, 0.1, 'NLMS', 'zero', [], []);

    case 5
        %------------------------------------------------------------------
        % [2.2] Fixed G*_0, no measurement noise
        %------------------------------------------------------------------
        spec_sim = new_spec(0, 0, 0, 'sans', 'G_0*', [], []);

    case 6
        %------------------------------------------------------------------
        % [2.3] Fixed G*_0, sweep of sigma_bs = [0, 2*sigma_s], sigma_be = 0
        %------------------------------------------------------------------
        spec_sim = new_spec(0, linspace(0, 2*sig_s, Np)', 0, 'sans', 'G_0*', [], []);

    case 7
        %------------------------------------------------------------------
        % [2.3] Influence of the filter sampling period on G*_0
        %------------------------------------------------------------------
        tab_dtf = [1 2 4];
        for r = 1:length(tab_dtf)
            spec_sim(r) = new_spec(0, linspace(0, 2*sig_s, Np)', 0, ...
                                   'sans', 'G_0*', [], tab_dtf(r)); %#ok<AGROW>
            spec_sim(r).label = sprintf('G^*_0, \\Deltat = %d dt_0', tab_dtf(r)); %#ok<AGROW>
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
            spec_sim(r) = new_spec(0, tab_sbs(r), tab_mu_nlms, ...
                                   'NLMS', 'zero', [], []); %#ok<AGROW>
            spec_sim(r).label = sprintf('\\sigma_{b_s} = %.2g', tab_sbs(r)); %#ok<AGROW>
        end

    case 10
        %------------------------------------------------------------------
        % [3.2d] Sweep of sigma_be = [0, sigma_s] for several (mu, sigma_bs)
        %------------------------------------------------------------------
        tab_pairs = [0.05 0;  0.5 0;  0.05 sig_s/2;  0.5 sig_s/2];   % [mu sigma_bs]
        for r = 1:size(tab_pairs, 1)
            spec_sim(r) = new_spec(linspace(0, sig_s, Np)', tab_pairs(r,2), ...
                                   tab_pairs(r,1), 'NLMS', 'zero', [], []); %#ok<AGROW>
            spec_sim(r).label = sprintf('\\mu = %.2g, \\sigma_{b_s} = %.2g', ...
                                        tab_pairs(r,1), tab_pairs(r,2)); %#ok<AGROW>
        end

    case 11
        %------------------------------------------------------------------
        % [3.3] Sweep of mu, sigma_bs = sigma_be = 0.6: stationary source
        % (w1 = wi) versus the non-stationary 1 -> 5 rad/s source
        %------------------------------------------------------------------
        spec_sim    = new_spec(0.6, 0.6, tab_mu_nlms, 'NLMS', 'zero', true, []);
        spec_sim(2) = new_spec(0.6, 0.6, tab_mu_nlms, 'NLMS', 'zero', false, []);
        spec_sim(1).label = 'stationary source (\omega_1 = 1 rad/s)';
        spec_sim(2).label = 'non-stationary source (1 \rightarrow 5 rad/s)';

    case 12
        %------------------------------------------------------------------
        % LMS from zero, sigma_bs = sigma_be = 0, step equivalent to the
        % NLMS step 0.1 for the average power of the non-stationary source.
        % The LMS step is not normalised: it must stay below about
        % 2/(Nx*sigma_sm^2), and sigma_sm grows with w1 along the ramp.
        %------------------------------------------------------------------
        spec_sim = new_spec(0, 0, mu_lms_eq, 'LMS', 'zero', [], []);

    case 13
        %------------------------------------------------------------------
        % LMS, sweep of mu, sigma_bs = sigma_be = 0.6, up to the NLMS
        % equivalent of mu_N = 2 (stability limit)
        %------------------------------------------------------------------
        spec_sim = new_spec(0.6, 0.6, tab_mu_nlms*mu_lms_eq/0.1, 'LMS', 'zero', [], []);

    case 14
        %------------------------------------------------------------------
        % [3.2c] NLMS: influence of the filter sampling period
        %------------------------------------------------------------------
        tab_dtf = [1 2 4];
        for r = 1:length(tab_dtf)
            spec_sim(r) = new_spec(0, linspace(0, sig_s, Np)', 0.1, ...
                                   'NLMS', 'zero', [], tab_dtf(r)); %#ok<AGROW>
            spec_sim(r).label = sprintf('NLMS, \\Deltat = %d dt_0', tab_dtf(r)); %#ok<AGROW>
        end

    case 15
        %------------------------------------------------------------------
        % [4.1] RLS check: stationary source, no measurement noise
        %------------------------------------------------------------------
        spec_sim = new_spec(0, 0, 0.99, 'RLS', 'zero', true, []);

    case 16
        %------------------------------------------------------------------
        % [4.1] Convergence of NLMS, LMS and RLS: stationary source, no
        % measurement noise (learning curves)
        %------------------------------------------------------------------
        spec_sim    = new_spec(0, 0, 0.1,       'NLMS', 'zero', true, []);
        spec_sim(2) = new_spec(0, 0, 1,         'NLMS', 'zero', true, []);
        spec_sim(3) = new_spec(0, 0, mu_lms_st, 'LMS',  'zero', true, []);
        spec_sim(4) = new_spec(0, 0, 0.99,      'RLS',  'zero', true, []);
        spec_sim(1).label = 'NLMS, \mu = 0.1';
        spec_sim(2).label = 'NLMS, \mu = 1';
        spec_sim(3).label = sprintf('LMS, \\mu = %.2g', mu_lms_st);
        spec_sim(4).label = 'RLS, \lambda = 0.99';

    case 17
        %------------------------------------------------------------------
        % [4.1] RLS: influence of the forgetting factor lambda without
        % measurement noise, stationary and non-stationary source
        %------------------------------------------------------------------
        spec_sim    = new_spec(0, 0, tab_lambda, 'RLS', 'zero', true, []);
        spec_sim(2) = new_spec(0, 0, tab_lambda, 'RLS', 'zero', false, []);
        spec_sim(1).label = 'RLS, stationary source';
        spec_sim(2).label = 'RLS, non-stationary source';

    case 18
        %------------------------------------------------------------------
        % [4.2] RLS: sweep of lambda with sigma_bs = sigma_be = 0.6,
        % stationary and non-stationary source (compare with case 11)
        %------------------------------------------------------------------
        spec_sim    = new_spec(0.6, 0.6, tab_lambda, 'RLS', 'zero', true, []);
        spec_sim(2) = new_spec(0.6, 0.6, tab_lambda, 'RLS', 'zero', false, []);
        spec_sim(1).label = 'RLS, stationary source';
        spec_sim(2).label = 'RLS, non-stationary source';

    case 19
        %------------------------------------------------------------------
        % [4.2] Sweep of sigma_bs = [0, 2*sigma_s], sigma_be = 0,
        % non-stationary source: G*_0, NLMS and RLS (compare with 2 and 6)
        %------------------------------------------------------------------
        tab_sbs = linspace(0, 2*sig_s, Np)';
        spec_sim    = new_spec(0, tab_sbs, 0,    'sans', 'G_0*', false, []);
        spec_sim(2) = new_spec(0, tab_sbs, 0.1,  'NLMS', 'zero', false, []);
        spec_sim(3) = new_spec(0, tab_sbs, 0.99, 'RLS',  'zero', false, []);
        spec_sim(4) = new_spec(0, tab_sbs, 0.999,'RLS',  'zero', false, []);
        spec_sim(1).label = 'fixed G^*_0';
        spec_sim(2).label = 'NLMS, \mu = 0.1';
        spec_sim(3).label = 'RLS, \lambda = 0.99';
        spec_sim(4).label = 'RLS, \lambda = 0.999';

    case 20
        %------------------------------------------------------------------
        % [4.2] Sweep of sigma_be = [0, sigma_s] with sigma_bs = 0: NLMS
        % and RLS, non-stationary source
        %------------------------------------------------------------------
        tab_sbe = linspace(0, sig_s, Np)';
        spec_sim    = new_spec(tab_sbe, 0, 0.1,   'NLMS', 'zero', false, []);
        spec_sim(2) = new_spec(tab_sbe, 0, 0.5,   'NLMS', 'zero', false, []);
        spec_sim(3) = new_spec(tab_sbe, 0, 0.99,  'RLS',  'zero', false, []);
        spec_sim(4) = new_spec(tab_sbe, 0, 0.999, 'RLS',  'zero', false, []);
        spec_sim(1).label = 'NLMS, \mu = 0.1';
        spec_sim(2).label = 'NLMS, \mu = 0.5';
        spec_sim(3).label = 'RLS, \lambda = 0.99';
        spec_sim(4).label = 'RLS, \lambda = 0.999';

    case 21
        %------------------------------------------------------------------
        % [4.2] Tracking of the non-stationary source with noise
        % (sigma_bs = sigma_be = 0.6): NLMS versus RLS learning curves
        %------------------------------------------------------------------
        spec_sim    = new_spec(0.6, 0.6, 0.1,   'NLMS', 'zero', false, []);
        spec_sim(2) = new_spec(0.6, 0.6, 0.5,   'NLMS', 'zero', false, []);
        spec_sim(3) = new_spec(0.6, 0.6, 0.99,  'RLS',  'zero', false, []);
        spec_sim(4) = new_spec(0.6, 0.6, 0.999, 'RLS',  'zero', false, []);
        spec_sim(1).label = 'NLMS, \mu = 0.1';
        spec_sim(2).label = 'NLMS, \mu = 0.5';
        spec_sim(3).label = 'RLS, \lambda = 0.99';
        spec_sim(4).label = 'RLS, \lambda = 0.999';

    case 22
        %------------------------------------------------------------------
        % [4.1] RLS: influence of the initial matrix P(0) = P0*I,
        % stationary source, no measurement noise (learning curves)
        %------------------------------------------------------------------
        tab_P0 = [100 1 0.01];
        for r = 1:length(tab_P0)
            spec_sim(r) = new_spec(0, 0, 0.99, 'RLS', 'zero', true, []); %#ok<AGROW>
            spec_sim(r).P0    = tab_P0(r); %#ok<AGROW>
            spec_sim(r).label = sprintf('RLS, \\lambda = 0.99, P_0 = %g', tab_P0(r)); %#ok<AGROW>
        end

    case 23
        %------------------------------------------------------------------
        % [4.2] RLS: influence of P0 with measurement noise
        % (sigma_bs = sigma_be = 0.6), stationary source (learning curves)
        %------------------------------------------------------------------
        tab_P0 = [100 1 0.01];
        for r = 1:length(tab_P0)
            spec_sim(r) = new_spec(0.6, 0.6, 0.999, 'RLS', 'zero', true, []); %#ok<AGROW>
            spec_sim(r).P0    = tab_P0(r); %#ok<AGROW>
            spec_sim(r).label = sprintf('RLS, \\lambda = 0.999, P_0 = %g', tab_P0(r)); %#ok<AGROW>
        end

    case 24
        %------------------------------------------------------------------
        % [3.2d] NLMS regularisation: sweep of sigma_be = [0, sigma_s],
        % mu = 0.05, sigma_bs = 0, with the original eps = 1e-7 and the
        % default eps = 10 of init_filtre
        %------------------------------------------------------------------
        tab_eps = [1e-7 1 10];
        for r = 1:length(tab_eps)
            spec_sim(r) = new_spec(linspace(0, sig_s, Np)', 0, 0.05, ...
                                   'NLMS', 'zero', [], []); %#ok<AGROW>
            spec_sim(r).eps   = tab_eps(r); %#ok<AGROW>
            spec_sim(r).label = sprintf('NLMS, \\mu = 0.05, \\epsilon = %g', tab_eps(r)); %#ok<AGROW>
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
s.P0         = [];          % RLS initial matrix scale ([] = default)
s.eps        = [];          % NLMS regularisation ([] = default)
s.label      = '';          % legend of the run in multi-run studies

% Total number of cases
s.Nrho = length(tab_sigbe) * length(tab_sigbs) * length(tab_mu);
end
