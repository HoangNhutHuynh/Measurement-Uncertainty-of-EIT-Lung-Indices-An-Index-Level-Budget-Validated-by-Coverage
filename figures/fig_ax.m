function ax = fig_ax(ax, ttl)
%FIG_AX  Apply the house style to an axes; ttl = '(a) ...' (left-aligned).
%   Author: Hoang Nhut Huynh
S = figstyle();
set(ax, 'FontName', S.font, 'FontSize', S.fs, 'LabelFontSizeMultiplier', S.fsl / S.fs, ...
    'TitleFontSizeMultiplier', S.fsl / S.fs, 'TickDir', 'out', 'Box', 'off', ...
    'LineWidth', 0.5, 'TickLength', [0.015 0.015], 'Layer', 'top');
hold(ax, 'on');
if nargin > 1 && ~isempty(ttl)
    title(ax, ttl, 'FontWeight', 'normal', 'FontSize', S.fsl);   % explicit: no auto-shrink
    ax.TitleHorizontalAlignment = 'left';
end
end
