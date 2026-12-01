function save_figure(fig, rootDir, name)
%SAVE_FIGURE  Export a figure as a PNG (110 dpi) in the project figures/ folder.
%
%   save_figure(fig, rootDir, name) writes <rootDir>/figures/<name>.png.
%
% Project helper (not part of the course package).
outDir = fullfile(rootDir, 'figures');
if ~exist(outDir, 'dir')
    mkdir(outDir);
end
fileName = fullfile(outDir, [name '.png']);
exportgraphics(fig, fileName, 'Resolution', 110);
fprintf('  figure saved: %s\n', fileName);
end
