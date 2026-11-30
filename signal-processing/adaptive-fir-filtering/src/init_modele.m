function [simulation, source, canal] = init_modele(spec)

% [simulation, source, canal] = init_modele;
% [simulation, source, canal] = init_modele(spec);
%--------------------------------------------------------------------------
% Initialisation of the simulated model
%--------------------------------------------------------------------------
% simulation.dt  : sampling period (s)
% simulation.hor : simulation horizon (s)
%
% source : narrow-band noise generator H(p) = w1^2/(p^2 + 2 xi1 w1 p + w1^2)
%   source.wi : initial centre angular frequency (rad/s)
%   source.wf : final centre angular frequency (rad/s); the Simulink model
%               sweeps w1 linearly from wi to wf over the horizon
%               (wi = wf gives a stationary source)
%   source.xi : damping ratio xi1
%
% spec  : optional run specification (from specif_simu). If spec.stationary
%         is true the source is stationary (wf = wi); if it is false the
%         ramp wi -> wf below is used; if it is empty the default is kept.
%
% canal : acoustic duct F(p) = g w2^2/(p^2 + 2 xi2 w2 p + w2^2)
%   canal.w  : resonance angular frequency w2 (rad/s)
%   canal.xi : damping ratio xi2
%   canal.g  : static gain
%--------------------------------------------------------------------------

% -- Simulation parameters --
fc = 5/2/pi;                        % highest frequency to represent (Hz)
simulation.dt  = 1/(20*fc);         % sampling period (s)
simulation.hor = 125;               % simulation horizon (s)

% -- Acoustic noise source --
source.wi = 1;          % initial angular frequency (rad/s)
source.wf = 5;          % final angular frequency (rad/s) -> non-stationary source
source.xi = 0.01;       % damping ratio
rng('default');         % reproducible MATLAB random numbers

% Optional stationary-source toggle (wi = wf) from the run specification
if nargin >= 1 && isfield(spec, 'stationary') && ~isempty(spec.stationary)
    if spec.stationary
        source.wf = source.wi;      % stationary source
    end
end

% -- Acoustic channel (duct) --
canal.w  = 3;           % angular frequency (rad/s)
canal.xi = 0.3;         % damping ratio
canal.g  = 0.9;         % gain
