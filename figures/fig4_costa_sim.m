function fig4_costa_sim()
%FIG4_COSTA_SIM  Prior-averaged coverage of Costa CL / OD / Pcross (E2).
%   (a-c) coverage by curve fit (none, poly2, poly3, movmean3) for
%         GN_noser@1 (markers) and the range over all 8 reconstructors
%         (vertical bars); CL and OD averaged over their 8 PEEP levels.
%         Grey band = Monte-Carlo 95% range around 0.95 for n = 100.
%   (d)   half-width of the Pcross interval (cmH2O), same layout.
%   Data: E2_prior_coverage.csv of the GN and GREIT runs.
%   One column, 90 x 95 mm.
%
%   Author: Hoang Nhut Huynh

S = figstyle(); R = fig_runs();
fits = {'none', 'poly2', 'poly3', 'movmean3'}; flab = {'none', 'p2', 'p3', 'mm3'};
grp  = {'CL', 'OD', 'Pcross'}; glab = {'CL', 'OD', 'P_{cross}'}; nf = numel(fits); ng = numel(grp); nm = numel(S.methods);
typ  = {'noise', 'mod', 'shift'};
C = nan(nm, nf, ng, 3); W = nan(nm, nf, 3); n = 0;
for run = {R.e2_gn, R.e2_greit}
    T = readtable(fullfile(run{1}, 'E2_prior_coverage.csv'));
    n = max(n, max(T.n_valid));
    for m = 1:nm
        for k = 1:nf
            sel = strcmp(T.method, S.methods{m}) & strcmp(T.fit, fits{k});
            if ~any(sel) || ~isnan(C(m, k, 1, 1)), continue; end
            for g = 1:ng
                q = sel & startsWith(T.quantity, grp{g});
                for t = 1:3, C(m, k, g, t) = mean(T.(['cov_prior_' typ{t}])(q), 'omitnan'); end
            end
            q = sel & strcmp(T.quantity, 'Pcross');
            for t = 1:3, W(m, k, t) = T.(['hw_' typ{t}])(q); end
        end
    end
end
mc = S.z * sqrt(0.95 * 0.05 / n);
jn = find(strcmp(S.methods, 'GN_noser@1'));

fh = fig_new(S.w1, 9.5);
tl = tiledlayout(fh, 2, 3, 'TileSpacing', 'compact', 'Padding', 'compact');
d = 0.22; x = 1:nf;
for g = 1:ng
    ax = fig_ax(nexttile(tl, g), sprintf('(%s) %s', char('a' + g - 1), glab{g}));
    fill(ax, [0.5 nf + 0.5 nf + 0.5 0.5], 0.95 + mc * [-1 -1 1 1], S.c.band, 'EdgeColor', 'none');
    yline(ax, 0.95, 'k:', 'LineWidth', 0.5);
    h = gobjects(1, 3);
    for t = 1:3
        xx = x + (t - 2) * d;
        lo = min(C(:, :, g, t), [], 1); hi = max(C(:, :, g, t), [], 1);
        plot(ax, [xx; xx], [lo; hi], '-', 'Color', S.c.(typ{t}), 'LineWidth', 0.6);
        h(t) = plot(ax, xx, C(jn, :, g, t), S.mk.(typ{t}), 'LineStyle', 'none', ...
            'MarkerSize', S.ms, 'MarkerFaceColor', S.c.(typ{t}), 'MarkerEdgeColor', S.c.(typ{t}));
    end
    set(ax, 'XLim', [0.5 nf + 0.5], 'YLim', [-0.03 1.08], 'XTick', x, 'XTickLabel', flab, ...
        'XTickLabelRotation', 90, 'YTick', 0:0.25:1);   % 4 labels did not fit horizontally
    if g == 1, ylabel(ax, 'coverage'); else, set(ax, 'YTickLabel', []); end
end
ax = fig_ax(nexttile(tl, 4, [1 3]), '(d) P_{cross} half-width');
for t = 1:3
    xx = x + (t - 2) * d;
    lo = min(W(:, :, t), [], 1); hi = max(W(:, :, t), [], 1);
    plot(ax, [xx; xx], [lo; hi], '-', 'Color', S.c.(typ{t}), 'LineWidth', 0.6);
    h(t) = plot(ax, xx, W(jn, :, t), S.mk.(typ{t}), 'LineStyle', 'none', ...
        'MarkerSize', S.ms, 'MarkerFaceColor', S.c.(typ{t}), 'MarkerEdgeColor', S.c.(typ{t}));
end
set(ax, 'XLim', [0.5 nf + 0.5], 'XTick', x, 'XTickLabel', flab);   % same codes as (a-c) and the caption
ylim(ax, [0 max(W(:)) * 1.6]);                % room for the legend
ylabel(ax, 'half-width (cmH_2O)');
legend(ax, h, typ, 'Location', 'northeast', 'Box', 'off', 'FontSize', S.fs, ...
    'Orientation', 'horizontal');
fig_export(fh, 'fig4_costa_sim');
fprintf('fig4: n = %d test cases, MC range 0.95 +- %.3f\n', n, mc);
end
