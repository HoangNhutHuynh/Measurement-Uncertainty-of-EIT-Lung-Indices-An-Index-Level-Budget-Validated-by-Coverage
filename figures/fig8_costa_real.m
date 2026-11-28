function fig8_costa_real()
%FIG8_COSTA_REAL  Costa analysis of the decremental PEEP limbs (E8).
%   (a-d) collapse (CL) and overdistension (OD) per PEEP step for the
%         curve fits 'none' (solid) and 'poly2' (dashed); bars = 95%
%         breath-bootstrap intervals. Raw values only: the bias shift is
%         applied to Pcross alone (a shifted CL / OD can leave [0, 100] %).
%   (e)   Pcross per recording and fit: raw value with the noise-only
%         (black) and breath-bootstrap (grey) intervals; bias-shifted value
%         with the shift interval (blue). 'edge': Pcross within half a PEEP
%         step of the range end, not identified, not shifted.
%   Two columns, 190 x 85 mm.
%
%   Author: Hoang Nhut Huynh

S = figstyle(); R = fig_runs();
T = readtable(fullfile(R.e8, 'E8_real_costa.csv'));
rec = {'g08-c003', 'g08-c017', 'g10-c019', 'g10-c029'};
lab = {'g08 normal', 'g08 lavage', 'g10 lavage', 'g10 surfactant'};
fits = {'none', 'poly2'}; fls = {'-', '--'};
fh = fig_new(S.w2, 8.5);
tl = tiledlayout(fh, 2, 4, 'TileSpacing', 'compact', 'Padding', 'compact');
tl.OuterPosition = [0 0 0.985 1];                % right margin: tick labels of (e)
tiles = [1 2 5 6];
for r = 1:numel(rec)
    ax = fig_ax(nexttile(tl, tiles(r)), sprintf('(%s) %s', char('a' + r - 1), lab{r}));
    h = gobjects(1, 4); k = 0;
    for f = 1:2
        for q = {'CL', 'OD'}
            A = T(strcmp(T.file, rec{r}) & strcmp(T.fit, fits{f}) & startsWith(T.quantity, [q{1} '@']), :);
            p = cellfun(@(c) sscanf(c(find(c == '@') + 1:end), '%f'), A.quantity);
            [p, o] = sort(p); A = A(o, :);
            if strcmp(q{1}, 'CL'), c = S.c.cl; m = 's'; else, c = S.c.od; m = 'o'; end
            if f == 1, fc = c; else, fc = 'w'; end
            k = k + 1;
            h(k) = errorbar(ax, p + (f - 1.5) * 0.6, A.point, A.point - A.boot_lo, ...
                A.boot_hi - A.point, 'LineStyle', fls{f}, 'Marker', m, 'Color', c, ...
                'MarkerFaceColor', fc, 'MarkerSize', S.ms - 0.5, 'CapSize', 0, 'LineWidth', S.lw);
        end
    end
    set(ax, 'XLim', [-2 27], 'XTick', 0:5:25, 'YLim', [-5 105], 'YTick', 0:25:100);
    if mod(r, 2) == 1, ylabel(ax, 'CL, OD (%)'); else, set(ax, 'YTickLabel', []); end
    if r > 2, xlabel(ax, 'PEEP (cmH_2O)'); else, set(ax, 'XTickLabel', []); end
    if r == 1
        lg = legend(ax, h, {'CL, none', 'OD, none', 'CL, poly2', 'OD, poly2'}, ...
            'Box', 'off', 'FontSize', S.fs, 'NumColumns', 4);
        lg.Layout.Tile = 'south';
    end
end

% ---- (e) Pcross forest -------------------------------------------------------
% rows = fit (tick labels, right), groups = recordings (header inside, left)
ax = fig_ax(nexttile(tl, 3, [2 2]), '(e) P_{cross}');
y = 0; yt = []; ytl = {};
for r = 1:numel(rec)
    y = y - 0.55;
    text(ax, -0.3, y, lab{r}, 'FontSize', S.fs, 'FontWeight', 'bold', 'VerticalAlignment', 'middle');
    for f = 1:2
        A = T(strcmp(T.file, rec{r}) & strcmp(T.fit, fits{f}) & strcmp(T.quantity, 'Pcross'), :);
        y = y - 0.8; yt(end+1) = y; ytl{end+1} = fits{f}; %#ok<AGROW>
        h1 = plot(ax, [A.boot_lo A.boot_hi], [y y] + 0.14, '-', 'Color', S.c.naive, 'LineWidth', 2.5);
        h2 = plot(ax, [A.noise_lo A.noise_hi], [y y] + 0.14, '-', 'Color', 'k', 'LineWidth', S.lw);
        h3 = plot(ax, A.point, y + 0.14, 'o', 'Color', 'k', 'MarkerFaceColor', 'k', 'MarkerSize', S.ms);
        if A.pcross_edge == 1
            text(ax, A.point + 0.35, y - 0.14, 'edge: not identified', 'FontSize', S.fs, ...
                'VerticalAlignment', 'middle');
        else
            h4 = plot(ax, [A.shift_lo A.shift_hi], [y y] - 0.14, '-', 'Color', S.c.shift, 'LineWidth', S.lw);
            plot(ax, A.point_shift, y - 0.14, S.mk.shift, 'Color', S.c.shift, ...
                'MarkerFaceColor', S.c.shift, 'MarkerSize', S.ms);
        end
    end
    y = y - 0.35;
    if r < numel(rec), yline(ax, y, '-', 'Color', [0.85 0.85 0.85], 'LineWidth', 0.5); end
end
xline(ax, 0:5:10, ':', 'Color', [0.6 0.6 0.6], 'LineWidth', 0.5);
set(ax, 'YLim', [y 0], 'YTick', fliplr(yt), 'YTickLabel', fliplr(ytl), 'XLim', [-0.5 10.5], ...
    'XTick', 0:2:10, 'YAxisLocation', 'right');
xlabel(ax, 'P_{cross} (cmH_2O)');
legend(ax, [h3 h2 h1 h4], {'raw', 'noise interval', 'bootstrap interval', 'shifted, shift interval'}, ...
    'Location', 'southoutside', 'NumColumns', 2, 'Box', 'off', 'FontSize', S.fs);   % inside it covered g08 normal
fig_export(fh, 'fig8_costa_real');
end
