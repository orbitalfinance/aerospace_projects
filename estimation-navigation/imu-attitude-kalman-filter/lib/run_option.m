function v = run_option(opts, name, default)
%RUN_OPTION  Value of an optional run setting, or its default.
%
%   v = run_option(opts, name, default) returns opts.(name) when the struct
%   opts has a non-empty field called name, and default otherwise. The
%   filter scripts read their switches and tuning values through this
%   function, so that run_all_filters.m (or the user) can override them by
%   defining a struct RUN_OPTIONS before running a script.
%
% Project helper (not part of the course package).
if isstruct(opts) && isfield(opts, name) && ~isempty(opts.(name))
    v = opts.(name);
else
    v = default;
end
end
