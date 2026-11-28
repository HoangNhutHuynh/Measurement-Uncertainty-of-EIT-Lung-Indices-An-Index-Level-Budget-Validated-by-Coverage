function fig2_error_budget()
%FIG2_ERROR_BUDGET  Why noise-only intervals fail: bias vs noise half-width.
%   (a) |bias| / noise half-width per index, 8 reconstructors:
%       resolution bias  = g_blur - g_true  (E1_summary, nominal scenario 1)
%       model-error bias = b_mod            (E1_prior_coverage, prior ensemble)
%       divided by hw_noise of the same file. dEELI_rel has no resolution
%       bias (global sum), so it has no resolution marker.
%   (b, c) model error of CoV and RL per ensemble draw (shape m, belt
%       rotation), GN_noser@1, from E1_results.mat (Gens - Gtgt).
%   Two columns, 190 x 62 mm.
%
%   Author: Hoang Nhut Huynh

S = figstyle(); R = fig_runs();
nm = numel(S.methods); ni = numel(S.idx);
ratR = nan(nm, ni); ratM = ratR;
for run = {R.e1_gn, R.e1_greit}                 % GN run first: it owns GN_noser@1
    sm = readtable(fullfile(run{1}, 'E1_summary.csv'));
    pc = readtable(fullfile(run{1}, 'E1_prior_coverage.csv'));
    for m = 1:nm
        for i = 1:ni
            r = strcmp(sm.method, S.methods{m}) & strcmp(sm.index, S.idx{i}) & sm.scenario == 1;
            if any(r) && isnan(ratR(m, i)), ratR(m, i) = abs(sm.bias_resol(r)) / sm.hw_noise(r); end
            q = strcmp(pc.method, S.methods{m}) & strcmp(pc.index, S.idx{i});
            if any(q) && isnan(ratM(m, i)), ratM(m, i) = abs(pc.b_mod(q)) / pc.hw_noise(q); end
        end
    end
end
ratR(:, strcmp(S.idx, 'dEELI_rel')) = NaN;       % zero by construction

fh = fig_new(S.w2, 6.2);
tl = tiledlayout(fh, 1, 4, 'TileSpacing', 'compact', 'Padding', 'compact');

% ---- (a) ----------------------------------------------------------------
ax = fig_ax(nexttile(tl, 1, [1 2]), '(a)');
fill(ax, [0.4 4.6 4.6 0.4], [0.05 0.05 1 1], S.c.band, 'EdgeColor', 'none');
off = ((1:nm) - (nm + 1) / 2) * 0.07;
for i = 1:ni
    h1 = plot(ax, i - 0.15 + off, ratR(:, i), S.mk.noise, 'MarkerSize', S.ms, ...
        'MarkerFaceColor', S.c.res, 'MarkerEdgeColor', S.c.res, 'LineStyle', 'none');
    h2 = plot(ax, i + 0.15 + off, ratM(:, i), S.mk.mod, 'MarkerSize', S.ms, ...
        'MarkerFaceColor', S.c.shift, 'MarkerEdgeColor', S.c.shift, 'LineStyle', 'none');
end
text(ax, ni - 0.15, 0.12, 'none', 'FontSize', S.fs, 'HorizontalAlignment', 'center', ...
    'Color', S.c.res);
yline(ax, 1, 'k:', 'LineWidth', 0.5);
set(ax, 'YScale', 'log', 'XLim', [0.4 ni + 0.6], 'YLim', [0.05 3000], 'XTick', 1:ni, ...
    'XTickLabel', S.ilab, 'YTick', [0.1 1 10 100]);
ylabel(ax, '|bias| / noise half-width');
legend(ax, [h1 h2], {'resolution  |g_{blur} - g_{true}|', 'model error  |b_{mod}|'}, ...
    'Location', 'northeast', 'NumColumns', 1, 'Box', 'off', 'FontSize', S.fs);   % inside, above the data (rev. 2026-11-25)

% ---- (b, c) -------------------------------------------------------------
E = load(fullfile(R.e1_gn, 'E1_results.mat'), 'Gens', 'Gtgt', 'ens_m', 'ens_th', 'methods');
j = find(strcmp(cellstr(E.methods), 'GN_noser@1'), 1);
lab = {'(b) CoV, NOSER 1', '(c) RL, NOSER 1'}; unit = {'CoV error (%)', 'RL error'};
for p = 1:2
    i = p + 1;                                       % CoV, RL
    err = E.Gens(:, j, i) - E.Gtgt(:, j, i);
    ax = fig_ax(nexttile(tl, 2 + p), lab{p});
    scatter(ax, E.ens_m, E.ens_th, 9, err, 'filled', 'MarkerEdgeColor', [0.3 0.3 0.3], ...
        'LineWidth', 0.25);
    lim = max(abs(err)); colormap(ax, fig_cmap('div')); clim(ax, [-lim lim]);
    cb = colorbar(ax, 'Location', 'eastoutside'); cb.FontSize = S.fs; cb.Label.String = unit{p};
    cb.Label.FontSize = S.fs;
    set(ax, 'XLim', [-0.125 0.125], 'YLim', [-17 17], 'XTick', [-0.1 0 0.1], 'YTick', -15:15:15, ...
        'XTickLabelRotation', 0);
    xlabel(ax, 'shape distortion m');
    if p == 1, ylabel(ax, 'belt rotation (\circ)'); end
end
fig_export(fh, 'fig2_error_budget');
end
