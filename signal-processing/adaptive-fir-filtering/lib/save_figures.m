function save_figures(fig_dir, prefix)

% save_figures(fig_dir, prefix);
%--------------------------------------------------------------------------
% Save every open figure as a PNG file (110 dpi) named
% <fig_dir>/<prefix>_<n>.png, n = 1, 2, ... in order of creation.
%--------------------------------------------------------------------------
if ~exist(fig_dir, 'dir')
    mkdir(fig_dir);
end
figs = findall(groot, 'Type', 'figure');
if isempty(figs)
    return
end
[~, idx] = sort([figs.Number]);
figs = figs(idx);
for k = 1:numel(figs)
    fname = fullfile(fig_dir, sprintf('%s_%d.png', prefix, k));
    exportgraphics(figs(k), fname, 'Resolution', 110);
end
fprintf('%d figure(s) saved to %s\n', numel(figs), fig_dir);
