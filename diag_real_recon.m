%DIAG_REAL_RECON  Is the speckled real-data TV image a data or a pipeline problem?
%   Reconstructs the mean tidal change of the gh_pleural_cavity reference
%   file (goev354005) in three ways and saves ONE figure
%   (runs/diag/diag_real_recon.png) plus the numbers in the console:
%     A  EIDORS only: circular 2-D model mk_common_model('c2c2',16), NOSER,
%        inv_solve on the eidors_readdata output (256 per frame, zeros on
%        the current electrodes; EIDORS filters with meas_select)
%     B  EIDORS only: the package's 2-D pig mesh (with electrode renumbering),
%        same NOSER, inv_solve directly
%     C  the package pipeline: idx_real_setup -> ops.A (the matrix E3/E4 use)
%   Run 1 (18:40): A and B show two lungs, C (GN_noser@0.03) is speckled.
%   B uses the raw EIDORS hyperparameter 0.03, C the dimensionless lambda
%   0.03 -> C is much less regularised. This version prints the lambda that
%   B corresponds to, scans lambda for C and shows C at that lambda.
%
%   Author: Hoang Nhut Huynh

setup_idxuq();
cfg = default_config();
reg = data_registry(); ent = reg.gh_pleural_cavity;
vv  = eidors_readdata(ent.ref_file);                 % 256 x T
vv  = real(double(vv));

% breath frames from the package (same as E3)
[ops, cfgd] = idx_real_setup(ent, cfg, 'GN_noser@0.03');
V  = idx_load_frames(ent.ref_file, ent, ops.M);
T  = idx_breath_table(V - mean(V, 2), ops, cfgd, ent.fs);
vi = mean(vv(:, T.ins), 2); vh = mean(vv(:, T.exp), 2);
fprintf('breaths: %d, nonzero channels per frame: %d\n', T.n, nnz(vh));

[st, ms] = mk_stim_patterns(16, 1, [0 1], [0 1], {'no_meas_current'}, 1);

% ---- A: EIDORS circle ------------------------------------------------------
imA = mk_common_model('c2c2', 16);
imA.fwd_model.stimulation = st; imA.fwd_model.meas_select = ms;
imA.RtR_prior = @prior_noser; imA.hyperparameter.value = 0.03;
imgA = inv_solve(imA, vh, vi);

% ---- B: EIDORS on the package pig mesh -------------------------------------
fB = ops.fmdl;                                        % renumbered pig mesh
imB = eidors_obj('inv_model', 'pig NOSER', 'fwd_model', fB, ...
    'reconst_type', 'difference', 'jacobian_bkgnd', struct('value', 1), ...
    'solve', @inv_solve_diff_GN_one_step, 'RtR_prior', @prior_noser);
imB.hyperparameter.value = 0.03;
imgB = inv_solve(imB, vh, vi);

% ---- C: package operator, lambda scan ---------------------------------------
JB  = calc_jacobian(mk_image(fB, 1));
RtR = calc_RtR_prior(imB);
sB  = sum(JB(:).^2) / full(sum(diag(RtR)));
lamB = 0.03 / sqrt(sB);
fprintf('EIDORS hyperparameter 0.03 on this mesh = dimensionless lambda %.3g\n', lamB);
fr  = @(x) sum(max(x, 0)) / max(sum(abs(x)), eps);
lams = unique([0.03 0.1 0.3 1 3 lamB]);
dv  = vi(ms) - vh(ms);
for L = lams
    oL = idx_make_ops(sprintf('GN_noser@%g', L), fB, cfgd);
    t  = oL.A * dv;
    fprintf('  GN_noser@%-8.3g  pixel positive fraction %.2f\n', L, fr(t * sign(sum(t))));
end
opsC = idx_make_ops(sprintf('GN_noser@%g', lamB), fB, cfgd);
tvC  = opsC.A * dv;

fh = figure('Position', [50 50 1300 400], 'Visible', 'off');
subplot(1, 3, 1); show_fem(imgA); axis image; title('A: EIDORS c2c2 NOSER');
subplot(1, 3, 2); show_fem(imgB); axis image; title('B: EIDORS pig mesh NOSER');
ax = subplot(1, 3, 3); idx_show(tvC, opsC, ax, sprintf('C: package, NOSER lambda %.2g', lamB));
od = fullfile(cfg.run.root, 'diag'); if ~exist(od, 'dir'), mkdir(od); end
print(fh, fullfile(od, 'diag_real_recon.png'), '-dpng', '-r110'); close(fh);

sA = -imgA.elem_data; sB = -imgB.elem_data;            % EIDORS: inspiration = negative
fprintf('positive fraction (sign so that sum > 0): A %.2f  B %.2f  C %.2f\n', ...
    fr(sA * sign(sum(sA))), fr(sB * sign(sum(sB))), fr(tvC * sign(sum(tvC))));
fprintf('saved %s\n', fullfile(od, 'diag_real_recon.png'));
