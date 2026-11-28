function fig3_coverage()
%FIG3_COVERAGE  Prior-averaged coverage of the index intervals (E1).
%   (a-d)  coverage of noise / mod / shift intervals, full scale [0 1]
%   (e-h)  zoom on mod / shift; open black diamond = hybrid (shift for
%          GI, CoV, RL; mod for dEELI_rel) with its 95% cluster-bootstrap
%          interval over test geometries (A1, vertical bar); grey band =
%          binomial range around 0.95 for n = 400 independent cases, kept
%          for reference (it understates the spread, review M1)
%   (i)    half-width ratio hw_shift / hw_mod
%   (j, k) per-draw coverage of the shift interval over the prior
%          (shape m, belt rotation), GN_noser@1, RL and dEELI_rel
%   Data: E1_prior_coverage.csv of the GN run (5 GN reconstructors) and
%   of the GREIT run (3 GREIT2D); E1_results.mat (CPdrawS) of the GN run;
%   A1_E1_cluster_ci.csv (cluster CIs, revision 2026-11-23).
%   Two columns, 190 x 135 mm.
%
%   Author: Hoang Nhut Huynh

S = figstyle(); R = fig_runs();
nm = numel(S.methods); ni = numel(S.idx);
f = {'cov_prior_noise', 'cov_prior_mod', 'cov_prior_shift', 'hw_mod', 'hw_shift', 'n_valid'};
V = nan(nm, ni, numel(f));
for run = {R.e1_gn, R.e1_greit}
    pc = readtable(fullfile(run{1}, 'E1_prior_coverage.csv'));
    for m = 1:nm
        for i = 1:ni
            q = strcmp(pc.method, S.methods{m}) & strcmp(pc.index, S.idx{i});
            if any(q) && isnan(V(m, i, 1))
                for k = 1:numel(f), V(m, i, k) = pc.(f{k})(q); end
            end
        end
    end
end
n  = max(V(:, :, 6), [], 'all');
% cluster-bootstrap CI of the hybrid coverage (shift; mod for dEELI_rel)
CI = nan(nm, ni, 2);
A1 = readtable(fullfile(R.a1, 'A1_E1_cluster_ci.csv'));
for m = 1:nm
    for i = 1:ni
        if i == 4, iv = 'mod'; else, iv = 'shift'; end
        q = strcmp(A1.method, S.methods{m}) & strcmp(A1.index, S.idx{i}) & strcmp(A1.interval, iv);
        if any(q), CI(m, i, :) = [A1.ci_lo(find(q, 1)), A1.ci_hi(find(q, 1))]; end
    end
end
mc = S.z * sqrt(0.95 * 0.05 / n);                       % MC range around 0.95
hyb = V(:, :, 3); hyb(:, 4) = V(:, 4, 2);               % hybrid: mod for dEELI_rel

fh = fig_new(S.w2, 13.5);
tl = tiledlayout(fh, 3, 4, 'TileSpacing', 'compact', 'Padding', 'compact');
x = 1:nm; d = 0.22;
typ = {'noise', 'mod', 'shift'};
L = 'abcdefghijk';
for i = 1:ni
    % ---- full scale ---------------------------------------------------------
    ax = fig_ax(nexttile(tl, i), sprintf('(%s) %s', L(i), S.ilab{i}));
    fill(ax, [0.5 nm + 0.5 nm + 0.5 0.5], 0.95 + mc * [-1 -1 1 1], S.c.band, 'EdgeColor', 'none');
    yline(ax, 0.95, 'k:', 'LineWidth', 0.5);
    h = gobjects(1, 3);
    for t = 1:3
        h(t) = plot(ax, x + (t - 2) * d, V(:, i, t), S.mk.(typ{t}), 'LineStyle', 'none', ...
            'MarkerSize', S.ms, 'MarkerFaceColor', S.c.(typ{t}), 'MarkerEdgeColor', S.c.(typ{t}));
    end
    set(ax, 'XLim', [0.5 nm + 0.5], 'YLim', [-0.03 1.07], 'XTick', x, 'XTickLabel', [], ...
        'YTick', 0:0.25:1);
    if i == 1
        ylabel(ax, 'coverage');
        legend(ax, h, {'noise', 'mod', 'shift'}, 'Location', 'east', 'Box', 'off', ...
            'FontSize', S.fs);
    end
    % ---- zoom ---------------------------------------------------------------
    ax = fig_ax(nexttile(tl, ni + i), sprintf('(%s) %s, zoom', L(ni + i), S.ilab{i}));
    fill(ax, [0.5 nm + 0.5 nm + 0.5 0.5], 0.95 + mc * [-1 -1 1 1], S.c.band, 'EdgeColor', 'none');
    yline(ax, 0.95, 'k:', 'LineWidth', 0.5);
    xh = x + (i == 4) * (-d / 2) + (i < 4) * (d / 2);
    plot(ax, [xh; xh], [CI(:, i, 1)'; CI(:, i, 2)'], '-', 'Color', S.c.hyb, 'LineWidth', 0.6);
    hh = plot(ax, xh, hyb(:, i), 'd', 'LineStyle', 'none', ...
        'MarkerSize', S.ms + 3, 'MarkerEdgeColor', S.c.hyb, 'LineWidth', 0.6);
    for t = 2:3
        plot(ax, x + (t - 2.5) * d, V(:, i, t), S.mk.(typ{t}), 'LineStyle', 'none', ...
            'MarkerSize', S.ms, 'MarkerFaceColor', S.c.(typ{t}), 'MarkerEdgeColor', S.c.(typ{t}));
    end
    set(ax, 'XLim', [0.5 nm + 0.5], 'YLim', [0.75 1.025], 'XTick', x, 'XTickLabel', S.mcode, ...
        'XTickLabelRotation', 90, 'YTick', 0.75:0.05:1);
    if i == 1, ylabel(ax, 'coverage'); end
    if i == 4          % empty lower part of (h); in (e) the legend ran into (f)
        legend(ax, hh, {'hybrid, cluster 95% CI'}, 'Location', 'southwest', 'Box', 'off', 'FontSize', S.fs);
    end
end

% ---- (i) half-width ratio ----------------------------------------------------
ax = fig_ax(nexttile(tl, 2 * ni + 1, [1 2]), '(i) half-width, shift / mod');
off = ((1:nm) - (nm + 1) / 2) * 0.08;
for i = 1:ni
    plot(ax, i + off, V(:, i, 5) ./ V(:, i, 4), S.mk.shift, 'LineStyle', 'none', ...
        'MarkerSize', S.ms, 'MarkerFaceColor', S.c.shift, 'MarkerEdgeColor', S.c.shift);
end
yline(ax, 1, 'k:', 'LineWidth', 0.5);
set(ax, 'XLim', [0.4 ni + 0.6], 'YLim', [0 1.1], 'XTick', 1:ni, 'XTickLabel', S.ilab, ...
    'YTick', 0:0.25:1);
ylabel(ax, 'half-width ratio');                 % subscripted label overlapped the tick labels

% ---- (j, k) per-draw coverage maps -------------------------------------------
E = load(fullfile(R.e1_gn, 'E1_results.mat'), 'CPdrawS', 'pr_m', 'pr_th', 'methods');
j = find(strcmp(cellstr(E.methods), 'GN_noser@1'), 1);
pk = {3, 'j'; 4, 'k'};
for p = 1:2
    i = pk{p, 1};
    ax = fig_ax(nexttile(tl, 2 * ni + 2 + p), sprintf('(%s) %s, NOSER 1', pk{p, 2}, S.ilab{i})   % 'shift' is in the caption; long title ran over the colorbar);
    scatter(ax, E.pr_m, E.pr_th, 12, E.CPdrawS(:, j, i), 'filled', ...
        'MarkerEdgeColor', [0.3 0.3 0.3], 'LineWidth', 0.25);
    colormap(ax, fig_cmap('seq')); clim(ax, [0 1]);
    set(ax, 'XLim', [-0.125 0.125], 'YLim', [-17 17], 'XTick', [-0.1 0 0.1], 'YTick', -15:15:15, ...
        'XTickLabelRotation', 0);
    xlabel(ax, 'shape distortion m');
    if p == 1, ylabel(ax, 'belt rotation (\circ)'); end
    if p == 2
        cb = colorbar(ax, 'eastoutside'); cb.FontSize = S.fs;
        cb.Label.String = 'per-draw coverage'; cb.Label.FontSize = S.fs;
    end
end
fig_export(fh, 'fig3_coverage');
fprintf('fig3: n = %d test cases, binomial range 0.95 +- %.3f; lowest cluster CI %.3f\n', ...
    n, mc, min(CI(:, :, 1), [], 'all'));
end
