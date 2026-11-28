function fig6_peep_absolute()
%FIG6_PEEP_ABSOLUTE  Absolute indices along the PEEP trials (E9, E7).
%   (a-e) EELI_rel per PEEP step: model-corrected value with its 95%
%         interval (breath bootstrap x model-error draw, E9), raw value as
%         small grey dots; solid = increasing PEEP, dashed = decreasing.
%   (f-j) CoV per PEEP step: raw value with the noise-only interval (grey),
%         bias-shifted value with the shift interval of the single 23-kg
%         contour (blue, E7), and with the contour inside the prior
%         (vermillion, A2 pool 'contour3', revision 2026-11-23).
%   Columns: g08 normal, g10 normal (rising limb only), g08 lavage,
%   g10 lavage, g10 surfactant. Each panel has its own y range.
%   Two columns, 190 x 95 mm.
%
%   Author: Hoang Nhut Huynh

S = figstyle(); R = fig_runs();
rec = {'g08-c003', 'g10-c005', 'g08-c017', 'g10-c019', 'g10-c029'};
lab = {'g08 normal', 'g10 normal', 'g08 lavage', 'g10 lavage', 'g10 surfactant'};
nr = numel(rec);
T9 = readtable(fullfile(R.e9, 'E9_real_eeli.csv'));
T7 = readtable(fullfile(R.e7, 'E7_real_intervals.csv'));
T7 = T7(strcmp(T7.dataset, 'dargaville_icm2010') & strcmp(T7.index, 'CoV'), :);
tok = regexp(T7.unit, '^(.*)_seg(\d+)_peep(\d+)_limb(\d)$', 'tokens', 'once');
T7.file = cellfun(@(t) t{1}, tok, 'UniformOutput', false);
T7.seg  = cellfun(@(t) str2double(t{2}), tok);
T7.peep = cellfun(@(t) str2double(t{3}), tok);
A2 = readtable(fullfile(R.a2, 'A2_real_intervals.csv'));
A2 = A2(strcmp(A2.pool, 'contour3') & strcmp(A2.index, 'CoV'), :);
[ok, ia] = ismember(T7.unit, A2.unit);
if ~all(ok), warning('fig6: %d CoV plateaus without A2 interval', nnz(~ok)); end
T7.pool_c  = nan(height(T7), 1); T7.pool_lo = T7.pool_c; T7.pool_hi = T7.pool_c;
T7.pool_c(ok)  = A2.corrected(ia(ok));
T7.pool_lo(ok) = A2.shift_lo(ia(ok));
T7.pool_hi(ok) = A2.shift_hi(ia(ok));

fh = fig_new(S.w2, 9.5);
tl = tiledlayout(fh, 2, nr, 'TileSpacing', 'compact', 'Padding', 'compact');
tl.OuterPosition = [0 0 0.985 1];                % right margin: last tick labels
for r = 1:nr
    % ---- EELI_rel --------------------------------------------------------
    A = T9(strcmp(T9.file, rec{r}), :);
    ax = fig_ax(nexttile(tl, r), sprintf('(%s) %s', char('a' + r - 1), lab{r}));
    h = gobjects(1, 3);
    for l = 1:2
        B = A(A.limb == l, :);
        if isempty(B), continue; end
        if l == 1, ls = '-'; fc = S.c.shift; else, ls = '--'; fc = 'w'; end
        h(l) = errorbar(ax, B.peep, B.corr_point, B.corr_point - B.corr_lo, ...
            B.corr_hi - B.corr_point, 'LineStyle', ls, 'Marker', 'o', 'Color', S.c.shift, ...
            'MarkerFaceColor', fc, 'MarkerSize', S.ms, 'CapSize', 2, 'LineWidth', S.lw);
        h(3) = plot(ax, B.peep, B.point, '.', 'Color', S.c.noise, 'MarkerSize', 5);
    end
    yl = [min([A.corr_lo; A.point], [], 'omitnan'), max([A.corr_hi; A.point], [], 'omitnan')];
    set(ax, 'XLim', [-2 27], 'XTick', 0:5:25, 'XTickLabel', {'0', '', '10', '', '20', ''}, ...
        'XTickLabelRotation', 0, 'YLim', yl + [-0.04 0.06] * diff(yl));   % no auto 45-deg labels
    if r == 1, ylabel(ax, '\DeltaEELI_{rel} (TV units)'); end
    if r == 2          % legend above the layout (inside (b) it ran over (c), rev. 2026-11-25)
        d1 = errorbar(ax, nan, nan, nan, 'LineStyle', '-', 'Marker', 'o', 'Color', S.c.shift, ...
            'MarkerFaceColor', S.c.shift, 'MarkerSize', S.ms, 'LineWidth', S.lw);
        d2 = errorbar(ax, nan, nan, nan, 'LineStyle', '--', 'Marker', 'o', 'Color', S.c.shift, ...
            'MarkerFaceColor', 'w', 'MarkerSize', S.ms, 'LineWidth', S.lw);
        d3 = plot(ax, nan, nan, '.', 'Color', S.c.noise, 'MarkerSize', 5);
        lg1 = legend(ax, [d1 d2 d3], {'increasing PEEP', 'decreasing PEEP', 'uncorrected'}, ...
            'Box', 'off', 'FontSize', S.fs, 'Orientation', 'horizontal');
        lg1.Layout.Tile = 'north';
    end
    if r == 3, xlabel(ax, 'PEEP (cmH_2O)'); end
    % ---- CoV ------------------------------------------------------------------
    C = sortrows(T7(strcmp(T7.file, rec{r}), :), 'seg');
    ax = fig_ax(nexttile(tl, nr + r), sprintf('(%s) %s', char('a' + nr + r - 1), lab{r}));
    x = C.seg;
    g1 = errorbar(ax, x - 0.25, C.point, C.point - C.noise_lo, C.noise_hi - C.point, ...
        'LineStyle', 'none', 'Marker', S.mk.noise, 'Color', S.c.noise, ...
        'MarkerFaceColor', S.c.noise, 'MarkerSize', S.ms - 0.5, 'CapSize', 0, 'LineWidth', S.lw);
    g2 = errorbar(ax, x, C.point_shift, C.point_shift - C.shift_lo, ...
        C.shift_hi - C.point_shift, 'LineStyle', 'none', 'Marker', S.mk.shift, ...
        'Color', S.c.shift, 'MarkerFaceColor', S.c.shift, 'MarkerSize', S.ms - 0.5, ...
        'CapSize', 0, 'LineWidth', S.lw);
    g3 = errorbar(ax, x + 0.25, C.pool_c, C.pool_c - C.pool_lo, C.pool_hi - C.pool_c, ...
        'LineStyle', 'none', 'Marker', 'd', 'Color', S.c.res, 'MarkerFaceColor', S.c.res, ...
        'MarkerSize', S.ms - 0.5, 'CapSize', 0, 'LineWidth', S.lw);
    tlab = cellstr(compose('%d', C.peep));
    if numel(x) > 7, tlab(2:2:end) = {''}; end   % 11 rotated labels overlapped; every other step
    ylo = min([C.noise_lo; C.shift_lo; C.pool_lo], [], 'omitnan');
    yhi = max([C.noise_hi; C.shift_hi; C.pool_hi], [], 'omitnan');
    set(ax, 'XLim', [0.3 max(x) + 0.7], 'XTick', x, 'XTickLabel', tlab, ...
        'XTickLabelRotation', 0, 'YLim', [ylo yhi] + [-0.04 0.04] * (yhi - ylo));
    if r == 1
        ylabel(ax, 'CoV (%)');
        lg = legend(ax, [g1 g2 g3], {'raw value, noise interval', ...
            'shift interval, 23-kg contour', 'shift interval, contour in prior'}, ...
            'Box', 'off', 'FontSize', S.fs, 'Orientation', 'horizontal');
        lg.Layout.Tile = 'south';
    end
    if r == 3, xlabel(ax, 'PEEP step (cmH_2O), in recording order'); end
end
fig_export(fh, 'fig6_peep_absolute');
end
