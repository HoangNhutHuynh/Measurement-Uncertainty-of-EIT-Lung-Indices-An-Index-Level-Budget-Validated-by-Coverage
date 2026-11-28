function fh = idx_inspect_plot(T, tvimg, ops, cfg, ttl)
%IDX_INSPECT_PLOT  Global signal with detected breaths + mean TV image.
%   Use it to check sign (inspiration must point up), breath detection and
%   image orientation before trusting CoV / RL on real data.
%
%   Author: Hoang Nhut Huynh

fh = idx_fig(cfg, 'Position', [100 100 1100 420]);
subplot(1, 2, 1);
plot(T.s, 'k-'); hold on;
plot(T.ins, T.s(T.ins), 'rv', 'MarkerFaceColor', 'r');
plot(T.exp, T.s(T.exp), 'b^', 'MarkerFaceColor', 'b');
xlabel('frame'); ylabel('global \DeltaZ (a.u.)');
title(sprintf('%s  (%d breaths)', ttl, T.n), 'Interpreter', 'none');
legend({'global', 'end-insp', 'end-exp'}, 'Location', 'best');
ax = subplot(1, 2, 2);
idx_show(tvimg, ops, ax, 'mean TV image');
if cfg.model.ventral_is_ymax, yl = 'top = ventral (assumed)'; else, yl = 'top = dorsal (assumed)'; end
if cfg.model.right_is_xmin, xl = 'left = patient right (assumed)'; else, xl = 'left = patient left (assumed)'; end
xlabel(ax, xl); ylabel(ax, yl);
end
