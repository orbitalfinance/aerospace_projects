function filtreRIF = init_filtre(simulation, canal, flagt)

% [filtreRIF] = init_filtre(simulation, canal, flagt);
%--------------------------------------------------------------------------
% Initialisation of the anti-noise FIR filter
%--------------------------------------------------------------------------
% simulation : simulation settings (from init_modele)
% canal      : acoustic duct model (from init_modele)
% flagt      : 1 to plot the comparison between F and G*_0
%
% filtreRIF.dt      : filter sampling period (s)
% filtreRIF.NomAlgo : name of the adaptation algorithm
% filtreRIF.NumAlgo : number of the adaptation algorithm (used by Simulink)
% filtreRIF.riG_ini : initial impulse response (column vector)
% filtreRIF.Nx      : length of the impulse response
%--------------------------------------------------------------------------

% -- Anti-noise filter settings --
dt      = 1*simulation.dt;  % sampling period
NomAlgo = 'NLMS';           % adaptation algorithm: 'sans' (none), 'NLMS', 'LMS', 'RLS'
Init    = 'zero';           % initial impulse response: 'zero' or 'G_0*'

% Algorithm number (the Simulink model does not accept strings).
% NOTE: only 'sans' (0) and 'NLMS' (1) are implemented in the Adapt_rif
% block of Simu_FIR.slx; 'LMS' and 'RLS' leave the filter unchanged.
switch NomAlgo
    case 'sans', NumAlgo = 0;
    case 'NLMS', NumAlgo = 1;
    case 'LMS',  NumAlgo = 2;
    case 'RLS',  NumAlgo = 3;
    otherwise
        error('init_filtre: unknown adaptation algorithm ''%s''.', NomAlgo);
end

%--------------------------------------------------------------------------
% FIR filter matched to the noise-free case ('G_0*')
%--------------------------------------------------------------------------
[riG_opt] = syn_fir_adapte(canal, dt, flagt);

%--------------------------------------------------------------------------
% Initial impulse response
%--------------------------------------------------------------------------
switch Init
    case 'zero'
        riG_ini = zeros(length(riG_opt), 1);
    case 'G_0*'
        riG_ini = riG_opt;
    otherwise
        error('init_filtre: unknown initialisation ''%s''.', Init);
end

%--------------------------------------------------------------------------
% Output structure
%--------------------------------------------------------------------------
filtreRIF.dt      = dt;                 % sampling period
filtreRIF.NomAlgo = NomAlgo;            % adaptation algorithm name
filtreRIF.NumAlgo = NumAlgo;            % adaptation algorithm number
filtreRIF.riG_ini = riG_ini;            % initial impulse response
filtreRIF.Nx      = length(riG_ini);    % impulse response length
