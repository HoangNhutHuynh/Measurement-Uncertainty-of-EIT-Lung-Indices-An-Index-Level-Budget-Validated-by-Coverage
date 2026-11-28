function fig_export(fh, name)
%FIG_EXPORT  Vector PDF + SVG and 600-dpi PNG in figures/out, then close.
%   The PDF/SVG keep the text editable and the size of the figure window
%   (final print size); prints the size for the legibility check.
%
%   Author: Hoang Nhut Huynh

odir = fullfile(fileparts(mfilename('fullpath')), 'out');
if ~exist(odir, 'dir'), mkdir(odir); end
f = fullfile(odir, name);
% Revision 2026-11-25: fix every font size before export. With the auto
% (multiplier) sizes MATLAB shrank titles and labels that contain sub-
% scripts (e.g. P_cross, EELI_rel, cmH_2O) in small tiles.
S = figstyle();
for a = findall(fh, 'Type', 'axes')'
    a.FontSize = S.fs;
    set([a.Title, a.XLabel, a.YLabel], 'FontSize', S.fsl);
end
for c = findall(fh, 'Type', 'colorbar')'
    c.FontSize = S.fs; c.Label.FontSize = S.fs;
end
set(findall(fh, 'Type', 'legend'), 'FontSize', S.fs);
drawnow;
exportgraphics(fh, [f '.pdf'], 'ContentType', 'vector', 'BackgroundColor', 'white');
exportgraphics(fh, [f '.png'], 'Resolution', 600, 'BackgroundColor', 'white');
try
    print(fh, [f '.svg'], '-dsvg', '-vector');
catch ME                                     % e.g. image data with transparency
    warning('fig_export:svg', '%s: SVG not written (%s); use the vector PDF.', name, ME.message);
end
p = get(fh, 'Position');
fprintf('%-24s %.1f x %.1f cm  -> %s.{pdf,svg,png}\n', name, p(3), p(4), f);
close(fh);
end
