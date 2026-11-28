function fig7_differential()
%FIG7_DIFFERENTIAL  Within-recording changes carry little model error (E7).
%   (a) CoV: reconstructed change vs target change in the pig-mesh ensemble
%       (100 draws x 4 vd_grad contrasts); solid = fitted gain k, band =
%       k*x +- 1.96 sd_res, dotted = identity.
%   (b) GI: reconstructed change vs change of the UNBLURRED truth (patch_sd
%       contrasts) and vs the PSF-blurred target; dotted = identity.
%   (c) share of the 45 real CoV pairs (segment vs PEEP-0 segment) whose
%       interval excludes zero, per interval type.
%   (d) real CoV changes: raw change with the noise interval (grey) and the
%       two-absolute-interval width (light), gain-corrected change with the
%       differential interval (blue); grouped by recording.
%   Two columns, 190 x 105 mm.
%
%   Author: Hoang Nhut Huynh

S = figstyle(); R = fig_runs();
K = load(fullfile(R.e7, 'E7_results.mat'), 'keep'); K = K.keep.dargaville_icm2010;
D = readtable(fullfile(R.e7, 'E7_diff_model.csv'));
P = readtable(fullfile(R.e7, 'E7_real_diff.csv'));
dc = D(strcmp(D.index, 'CoV'), :); dg = D(strcmp(D.index, 'GI'), :);

fh = fig_new(S.w2, 10.5);
tl = tiledlayout(fh, 2, 3, 'TileSpacing', 'compact', 'Padding', 'compact');

% ---- (a) CoV ------------------------------------------------------------
ax = fig_ax(nexttile(tl, 1), '(a) CoV, ensemble');
xt = K.Dt{2}(:); yh = K.Dh{2}(:);
xl = [min(xt) max(xt)] + [-1 1] * 0.05 * (max(xt) - min(xt));
fill(ax, [xl fliplr(xl)], [dc.k_mean * xl + S.z * dc.sd_res, fliplr(dc.k_mean * xl - S.z * dc.sd_res)], ...
    S.c.band, 'EdgeColor', 'none');
plot(ax, xt, yh, '.', 'Color', S.c.noise, 'MarkerSize', 4);
plot(ax, xl, xl, 'k:', 'LineWidth', 0.5);
plot(ax, xl, dc.k_mean * xl, '-', 'Color', S.c.shift, 'LineWidth', S.lw);
text(ax, 0.04, 0.96, sprintf('k = %.2f \\pm %.2f', dc.k_mean, dc.k_sd), 'Units', 'normalized', ...
    'VerticalAlignment', 'top', 'FontSize', S.fs);
set(ax, 'XLim', xl); axis(ax, 'square');
xlabel(ax, '\DeltaCoV target (%)'); ylabel(ax, '\DeltaCoV reconstructed (%)');

% ---- (b) GI ---------------------------------------------------------------
ax = fig_ax(nexttile(tl, 2), '(b) GI, ensemble');
xr = K.Dr{1}(:); xb = K.Dt{1}(:); yh = K.Dh{1}(:);
lim = max(abs([xr; xb; yh])) * 1.1;
h1 = plot(ax, xr, yh, 'o', 'Color', S.c.res, 'MarkerSize', 2);
h2 = plot(ax, xb, yh, '.', 'Color', S.c.noise, 'MarkerSize', 4);
xl = [-2.2 * lim, lim];                          % free left part holds legend and k
plot(ax, xl, xl, 'k:', 'LineWidth', 0.5);
text(ax, 0.03, 0.06, {'k_{raw} =', sprintf('%.2f \\pm %.2f', dg.k_mean_raw, dg.k_sd_raw)}, ...
    'Units', 'normalized', 'VerticalAlignment', 'bottom', 'FontSize', S.fs);
set(ax, 'XLim', xl, 'YLim', [-lim lim]);
xlabel(ax, '\DeltaGI target'); ylabel(ax, '\DeltaGI reconstructed');
legend(ax, [h1 h2], {'unblurred truth', 'blurred target'}, 'Location', 'northwest', ...
    'Box', 'off', 'FontSize', S.fs);

% ---- (c) share significant ------------------------------------------------
Pc = P(strcmp(P.index, 'CoV'), :);
fr = 100 * [mean(Pc.sig_noise), mean(Pc.sig_abs_naive), mean(Pc.sig_diff)];
ax = fig_ax(nexttile(tl, 3), sprintf('(c) real CoV pairs (n = %d)', height(Pc)));
cols = [S.c.noise; S.c.naive; S.c.shift];
for b = 1:3, bar(ax, b, fr(b), 0.6, 'FaceColor', cols(b, :), 'EdgeColor', 'none'); end
for b = 1:3
    text(ax, b, fr(b) + 2, sprintf('%.0f%%', fr(b)), 'HorizontalAlignment', 'center', ...
        'VerticalAlignment', 'bottom', 'FontSize', S.fs);
end
set(ax, 'XLim', [0.4 3.6], 'XTick', 1:3, 'XTickLabel', {'noise', 'two\newlineabsolute', 'within\newlinesubject'}, ...
    'YLim', [0 100], 'TickLabelInterpreter', 'tex');
ylabel(ax, 'interval excludes 0 (%)');

% ---- (d) real pairs ----------------------------------------------------------
tok = regexp(Pc.pair, '^(.*)_seg(\d+)_peep(\d+)_limb(\d)', 'tokens', 'once');
fl  = cellfun(@(t) t{1}, tok, 'UniformOutput', false);
pp  = cellfun(@(t) str2double(t{3}), tok);
rec = {'g08-c003', 'g10-c005', 'g08-c017', 'g10-c019', 'g10-c029'};
lab = {'g08 normal', 'g10 normal', 'g08 lavage', 'g10 lavage', 'g10 surfactant'};
ax = fig_ax(nexttile(tl, 4, [1 3]), '(d) real CoV changes vs PEEP 0');
x = 0; xt = []; xtl = {}; gap = 1.5; xc = nan(1, numel(rec));
for r = 1:numel(rec)
    q = find(strcmp(fl, rec{r}));
    if isempty(q), continue; end
    xx = x + (1:numel(q))';
    errorbar(ax, xx - 0.2, Pc.delta(q), Pc.hw_abs_naive(q), 'LineStyle', 'none', ...
        'Color', S.c.naive, 'CapSize', 0, 'LineWidth', 2.2);
    g1 = errorbar(ax, xx - 0.2, Pc.delta(q), Pc.hw_noise(q), 'LineStyle', 'none', ...
        'Marker', S.mk.noise, 'Color', S.c.noise, 'MarkerFaceColor', S.c.noise, ...
        'MarkerSize', S.ms - 1, 'CapSize', 0, 'LineWidth', S.lw);
    g2 = errorbar(ax, xx + 0.2, Pc.delta_corr(q), Pc.hw_diff(q), 'LineStyle', 'none', ...
        'Marker', S.mk.shift, 'Color', S.c.shift, 'MarkerFaceColor', S.c.shift, ...
        'MarkerSize', S.ms - 1, 'CapSize', 0, 'LineWidth', S.lw);
    xt = [xt; xx]; xtl = [xtl; cellstr(compose('%d', pp(q)))]; %#ok<AGROW>
    xc(r) = mean(xx);
    x = xx(end) + gap;
end
g0 = plot(ax, nan, nan, '-', 'Color', S.c.naive, 'LineWidth', 2.2);
yline(ax, 0, 'k:', 'LineWidth', 0.5);
yl = ylim(ax); ylim(ax, [yl(1) yl(2) + 0.12 * diff(yl)]); yl = ylim(ax);
for r = 1:numel(rec)
    if ~isnan(xc(r))
        text(ax, xc(r), yl(2), lab{r}, 'HorizontalAlignment', 'center', ...
            'VerticalAlignment', 'top', 'FontSize', S.fs);
    end
end
set(ax, 'XLim', [0 x - gap + 1], 'XTick', xt, 'XTickLabel', xtl, 'XTickLabelRotation', 90);
xlabel(ax, 'PEEP of the compared step (cmH_2O)'); ylabel(ax, '\DeltaCoV (%)');
lg = legend(ax, [g1 g0 g2], {'raw \Delta, noise', 'raw \Delta, two absolute intervals', ...
    '\Delta / k, within-subject'}, 'Box', 'off', 'FontSize', S.fs, 'Orientation', 'horizontal');
lg.Layout.Tile = 'south';                       % below the layout
fig_export(fh, 'fig7_differential');
end
