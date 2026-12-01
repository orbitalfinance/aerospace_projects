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
%              fields algo, init, dt_factor and P0 override the defaults below
%
% filtreRIF.dt      : filter sampling period (s)
% filtreRIF.NomAlgo : name of the adaptation algorithm
% filtreRIF.NumAlgo : number of the adaptation algorithm (used by Simulink)
% filtreRIF.riG_ini : initial impulse response (column vector)
% filtreRIF.Nx      : length of the impulse response
% filtreRIF.riG_opt : impulse response of G*_0 (reference)
% filtreRIF.lambda  : RLS forgetting factor (0 < lambda <= 1)
% filtreRIF.P0      : RLS initial matrix P(0) = P0*eye(Nx) (scalar P0 > 0)
% filtreRIF.eps     : NLMS regularisation, step mu/(phi'*phi + eps)
%--------------------------------------------------------------------------

% -- Anti-noise filter settings --
dt_factor = 1;              % filter sampling period = dt_factor * simulation.dt
NomAlgo   = 'NLMS';         % adaptation algorithm: 'sans' (none), 'NLMS', 'LMS', 'RLS'
Init      = 'zero';         % initial impulse response: 'zero' or 'G_0*'
lambda    = 0.99;           % RLS forgetting factor (overridden by the sweep)
P0        = 1;              % RLS initial matrix P(0) = P0*eye(Nx)
eps_nlms  = 10;             % NLMS regularisation: step mu/(phi'*phi + eps)
                            % (about 0.1% of Nx*sigma_s^2; see study 24)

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
    if isfield(spec, 'P0') && ~isempty(spec.P0)
        P0 = spec.P0;
    end
    if isfield(spec, 'eps') && ~isempty(spec.eps)
        eps_nlms = spec.eps;
    end
end

% The filter runs at a multiple of the fixed solver step simulation.dt
if dt_factor < 1 || dt_factor ~= round(dt_factor)
    error('init_filtre: dt_factor must be a positive integer (got %g).', dt_factor);
end
dt = dt_factor*simulation.dt;   % filter sampling period

% Algorithm number (the Simulink model does not accept strings).
% All four are implemented in the Adapt_rif block of Simu_FIR.slx.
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
filtreRIF.riG_opt = riG_opt;            % G*_0 (reference for the plots)
filtreRIF.lambda  = lambda;             % RLS forgetting factor
filtreRIF.P0      = P0;                 % RLS initial matrix scale
filtreRIF.eps     = eps_nlms;           % NLMS regularisation
