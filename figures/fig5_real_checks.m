function fig5_real_checks()
%FIG5_REAL_CHECKS  Real-data pipeline checks (E3, E4), companion of fig_real_images.
%   (a) observed / predicted SD of the per-breath indices (E3, gh reference
%       file, 42 breaths); predicted = measurement-noise Monte Carlo.
%   (b) dose response: change of global EELI relative to 0 ml, in units of
%       the global tidal variation at 0 ml (yG), for air in, air out and
%       fluid in (E4); bars = 95% moving-block bootstrap intervals.
%   One column, 90 x 55 mm.
%
%   Author: Hoang Nhut Huynh

S = figstyle(); R = fig_runs();
fh = fig_new(S.w1, 5.5);
tl = tiledlayout(fh, 1, 5, 'TileSpacing', 'compact', 'Padding', 'compact');

% ---- (a) ------------------------------------------------------------------
T = readtable(fullfile(R.e3, 'E3_noise_check.csv'));
ax = fig_ax(nexttile(tl, 1, [1 2]), '(a)');
lab = strrep(T.index, 'TVglob', 'TV_{glob}');
bar(ax, 1:height(T), T.ratio, 0.6, 'FaceColor', S.c.noise, 'EdgeColor', 'none');
yline(ax, 1, 'k:', 'LineWidth', 0.5);
set(ax, 'XLim', [0.4 height(T) + 0.6], 'XTick', 1:height(T), 'XTickLabel', lab, 'XTickLabelRotation', 0, ...
    'YLim', [0 2.2], 'YTick', 0:0.5:2);
ylabel(ax, 'SD observed / predicted');

% ---- (b) ------------------------------------------------------------------
T = readtable(fullfile(R.e4, 'E4_dose_response.csv'));
ax = fig_ax(nexttile(tl, 3, [1 3]), '(b)');
ser = {'air_in', 'air_out', 'fluid_in'};
lab = {'air in', 'air out', 'fluid in'};
col = {S.c.shift, S.c.shift, S.c.cl};
mk  = {'o', 'o', 's'}; face = {S.c.shift, 'w', S.c.cl}; ls = {'-', '--', '-'};
h = gobjects(1, 3);
for s = 1:3
    q = startsWith(T.quantity, [ser{s} '.yG@']);
    v = cellfun(@(c) sscanf(c(find(c == '@') + 1:end), '%f'), T.quantity(q));
    [v, o] = sort(v); y = T.point(q); lo = T.boot_lo(q); hi = T.boot_hi(q);
    y = y(o); lo = lo(o); hi = hi(o);
    xo = (s - 2) * 6;                                 % small offset (ml) against overlap
    h(s) = errorbar(ax, v + xo, y, y - lo, hi - y, 'LineStyle', ls{s}, 'Marker', mk{s}, ...
        'Color', col{s}, 'MarkerFaceColor', face{s}, 'MarkerSize', S.ms, 'CapSize', 2, ...
        'LineWidth', S.lw);
end
yline(ax, 0, 'k:', 'LineWidth', 0.5);
set(ax, 'XLim', [-20 320], 'XTick', 0:100:300);
xlabel(ax, 'volume (ml)'); ylabel(ax, '\DeltaEELI_{glob} / TV_{0 ml}');
legend(ax, h, lab, 'Location', 'southwest', 'Box', 'off', 'FontSize', S.fs);
fig_export(fh, 'fig5b_real_checks');
end
