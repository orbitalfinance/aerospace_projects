function filtreRIF = init_filtre(simulation, canal, flagt, spec)

% [filtreRIF] = init_filtre(simulation, canal, flagt);
% [filtreRIF] = init_filtre(simulation, canal, flagt, spec);
%--------------------------------------------------------------------------
% Initialisation of the anti-noise FIR filter
%--------------------------------------------------------------------------
% simulation : simulation settings (from init_modele)
% canal      : acoustic duct model (from init_modele)
% flagt      : 1 to plot the comparison between F and G*_0
% spec       : optional run specification (from specif_simu); its non-empty
%              fields algo, init and dt_factor override the defaults below
%
% filtreRIF.dt      : filter sampling period (s)
% filtreRIF.NomAlgo : name of the adaptation algorithm
% filtreRIF.NumAlgo : number of the adaptation algorithm (used by Simulink)
% filtreRIF.riG_ini : initial impulse response (column vector)
% filtreRIF.Nx      : length of the impulse response
%--------------------------------------------------------------------------

% -- Anti-noise filter settings --
dt_factor = 1;              % filter sampling period = dt_factor * simulation.dt
NomAlgo   = 'NLMS';         % adaptation algorithm: 'sans' (none), 'NLMS', 'LMS', 'RLS'
Init      = 'zero';         % initial impulse response: 'zero' or 'G_0*'

% Overrides from the run specification (specif_simu)
if nargin >= 4
    if isfield(spec, 'algo') && ~isempty(spec.algo)
        NomAlgo = spec.algo;
    end
    if isfield(spec, 'init') && ~isempty(spec.init)
        Init = spec.init;
    end
    if isfield(spec, 'dt_factor') && ~isempty(spec.dt_factor)
        dt_factor = spec.dt_factor;
    end
end

% The filter runs at a multiple of the fixed solver step simulation.dt
if dt_factor < 1 || dt_factor ~= round(dt_factor)
    error('init_filtre: dt_factor must be a positive integer (got %g).', dt_factor);
end
dt = dt_factor*simulation.dt;   % filter sampling period

% Algorithm number (the Simulink model does not accept strings).
% NOTE: 'sans' (0), 'NLMS' (1) and 'LMS' (2) are implemented in the
% Adapt_rif block of Simu_FIR.slx; 'RLS' (3) leaves the filter unchanged.
switch NomAlgo
    case 'sans', NumAlgo = 0;
    case 'NLMS', NumAlgo = 1;
    case 'LMS',  NumAlgo = 2;
    case 'RLS',  NumAlgo = 3;
        warning('init_filtre: RLS is not implemented in Simu_FIR.slx, the filter will not be adapted.');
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
