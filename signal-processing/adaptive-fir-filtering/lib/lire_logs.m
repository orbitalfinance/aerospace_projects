function [res_sim] = lire_logs(logsout)

% [res_sim] = lire_logs(logsout);
%--------------------------------------------------------------------------
% Reformatting of the simulation log
%--------------------------------------------------------------------------
% For every signal recorded in the log:
%   res_sim.name.values : values of signal 'name'
%   res_sim.name.time   : associated time vector
%--------------------------------------------------------------------------

% Elements present in the log
Nel   = logsout.numElements;        % number of elements
Names = logsout.getElementNames;    % list of names

% Loop over the elements
for kel = 1:Nel
    nom = Names{kel};

    % Extraction from the log
    signal = logsout.getElement(nom).Values.Data;
    temps  = logsout.getElement(nom).Values.Time;

    % Put time along the first dimension
    signal = squeeze(signal);
    if size(signal(1,:),2) == length(temps)
        signal = signal';
    end

    % Storage
    res_sim.(nom).values = signal;
    res_sim.(nom).time   = temps;
end
