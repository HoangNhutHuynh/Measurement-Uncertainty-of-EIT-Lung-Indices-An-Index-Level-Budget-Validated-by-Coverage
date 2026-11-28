function chk = idx_inspect_save(R, T, tvimg, ops, cfg, name, ttl, fs)
%IDX_INSPECT_SAVE  Numeric sanity checks of a real recording (no image needed).
%   Writes <name>_breaths.csv (frame_ins, frame_exp, global amplitude) and
%   returns checks that replace looking at the inspect figure:
%     n_breaths, period_s       breath detection
%     tv_pos_frac               sum(tv>0)/sum|tv| ; near 1 = sign is right,
%                               near 0 = flip ent.sign
%     tv_centroid_u, _v         centre of the positive TV image in anatomical
%                               coords (u: 0 = patient right; v: 0 = ventral).
%                               Supine lungs: u ~ 0.5, v ~ 0.5-0.6. Far off ->
%                               check ventral_is_ymax / right_is_xmin.
%   The inspect figure is drawn only when cfg.run.save_figs is true.
%
%   Author: Hoang Nhut Huynh

amp = T.s(T.ins) - T.s(T.exp);
writetable(table(T.ins(:), T.exp(:), amp(:), ...
    'VariableNames', {'frame_ins', 'frame_exp', 'global_amp'}), ...
    fullfile(R.dir, [name '_breaths.csv']));

p = max(tvimg, 0);
chk.n_breaths     = T.n;
chk.period_s      = T.Tb / fs;
chk.tv_pos_frac   = sum(p) / max(sum(abs(tvimg)), eps);
chk.tv_centroid_u = sum(ops.u .* p) / max(sum(p), eps);
chk.tv_centroid_v = sum(ops.v .* p) / max(sum(p), eps);
fprintf('%s: %d breaths, period %.2f s, TV>0 fraction %.2f, centroid (u,v) = (%.2f, %.2f)\n', ...
    ttl, chk.n_breaths, chk.period_s, chk.tv_pos_frac, chk.tv_centroid_u, chk.tv_centroid_v);

if cfg.run.save_figs
    fh = idx_inspect_plot(T, tvimg, ops, cfg, ttl);
    runlog_savefig(R, fh, name);
end
end
