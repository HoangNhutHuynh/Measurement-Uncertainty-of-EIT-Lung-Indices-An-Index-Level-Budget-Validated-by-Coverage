function [out, metrics] = E1_sim_coverage(cfg, R)
%E1_SIM_COVERAGE  Do index intervals cover, under noise, belt rotation and shape mismatch?
%   Claims tested
%   C1  predicted SD (MC / delta) of GI, CoV, RL, dEELI_rel = empirical SD
%       over noise realisations                       -> sd_ratio ~ 1
%   C2  the 95% interval covers the noise-free reconstructed index
%                                                      -> cov_res ~ 0.95
%   C3  the gap to the TRUE index is resolution / mismatch bias, measured
%       separately                                     -> bias_res, cov_true
%   C4  one scale factor kappa calibrated on mild scenarios (m <= calib_max_m,
%       rot = 0) restores coverage of the truth on the held-out scenarios
%                                                      -> cov_test_cal
%   Added references / estimates
%   g_blur  truth blurred to the mean PSF width of each method (sim_truth_blur):
%           bias_resol = g_blur - g_true, bias_model = g_res - g_blur
%   *_bc    coverage of the bootstrap bias-corrected point (U.point_bc)
%   *_mod   model-error-aware interval  g_hat +- z*sqrt(sd_noise^2 + sd_model^2).
%           sd_model = RMS over an ensemble of belt rotations and shape
%           distortions drawn from a prior (cfg.e1.ens_*) of the error of the
%           noise-free index against its TARGET for that draw: the truth, or
%           the PSF-blurred truth for indices flagged in cfg.e1.mod_target_blur
%           (default GI). It therefore contains the fixed model bias as well
%           as its spread. Fresh random draws, independent of the grid
%           scenarios it is tested on. Replaces the single factor kappa.
%           sd_model_nom (logged for comparison) = RMS deviation from the
%           nominal-geometry prediction, which misses the fixed bias.
%           cfg.e1.mod_stat: 'rms' (sd_model = RMS error) or 'q95'
%           (sd_model = q95(|error|) / z, so the half-width becomes
%           sqrt((z*sd_noise)^2 + q95^2)); q95 also bounds a bias that sits
%           on one side, which an RMS over a symmetric prior understates.
%           Both are logged: sd_model_rms, sd_model_q95.
%   C5  prior-averaged coverage: the *_mod interval is calibrated on average
%       over the mismatch prior, so it is tested on n_prior NEW scenarios
%       drawn from that same prior (seed prior_seed, independent of the
%       ensemble), n_prior_rep noise realisations each, against the same
%       target (truth, or blurred truth for mod_target_blur indices)
%                                 -> cov_prior_mod ~ 0.95 (also _rms, _q95,
%                                    and _noise = no model term, for contrast)
%       The fixed grid scenarios above show WHERE (edge of the prior) the
%       interval falls short; they cannot be expected to reach 0.95 each.
%       Written to E1_prior_coverage.csv.
%   *_shift bias-shifted model-error interval
%           (g_hat - b_mod) +- z*sqrt(sd_noise^2 + sd_err^2), with b_mod / sd_err
%           the mean / SD over the ensemble of (noise-free index - target).
%           Narrower than *_mod when the model error is mostly a fixed bias
%           (CoV, dEELI_rel). hw_* = mean interval half-width (noise / mod /
%           shift), logged on the grid and in the prior test.
%   Outputs in R.dir: E1_summary.csv, E1_results.mat, figures.
%
%   Author: Hoang Nhut Huynh

E = cfg.e1;
z = idx_z(cfg.uq.level);
names = idx_names(); ni = numel(names);

fmdl_inv = idx_make_fmdl(cfg.model.inv, cfg.model, 0);
nk = numel(cfg.recon.methods);
ops = cell(nk, 1);
for k = 1:nk
    ops{k} = idx_make_ops(cfg.recon.methods{k}, fmdl_inv, cfg);
end

% ---- resolution maps of every reconstructor (kept as numbers) -----------
res_pe = nan(nk, 2); res_rad = nan(nk, 2);     % [mean, 95th percentile]
RS = cell(nk, 1);
for k = 1:nk
    RS{k} = idx_resolution_maps(ops{k});
    res_pe(k, :)  = [mean(RS{k}.pe_elem, 'omitnan'),  idx_quantile(RS{k}.pe_elem, 0.95)];
    res_rad(k, :) = [mean(RS{k}.res_elem, 'omitnan'), idx_quantile(RS{k}.res_elem, 0.95)];
end
psf_sigma = res_rad(:, 1) / sqrt(2 * log(2));  % Gaussian width with the same half-max radius

% ---- model-error ensemble: noise-free indices under random mismatch -------
rsE = RandStream('mt19937ar', 'Seed', E.ens_seed);
ens_m  = E.ens_m_range(1)   + diff(E.ens_m_range)   * rand(rsE, E.n_ens, 1);
ens_th = E.ens_rot_range(1) + diff(E.ens_rot_range) * rand(rsE, E.n_ens, 1);
st0  = sim_states(idx_make_fmdl(cfg.model.fine, cfg.model, 0), cfg, 0);
Gnom = nan(nk, ni); Gens = nan(E.n_ens, nk, ni); Gtgt = Gens;
i4 = find(strcmp(idx_names(), 'dEELI_rel'));
tb = logical(E.mod_target_blur(:)');                % per index: blurred-truth target?
for k = 1:nk, Gnom(k, :) = idx_vec(idx_from_states(st0, ops{k}, cfg)); end
for e = 1:E.n_ens
    fe = idx_make_fmdl(cfg.model.fine, cfg.model, ens_m(e));
    st = sim_states(fe, cfg, ens_th(e));
    gt_e = idx_vec(st.truth.g);
    dr = sim_eeli_rec(fe, cfg, ens_th(e), ops);     % dEELI_rel as the test estimates it (P0-02)
    for k = 1:nk
        Gens(e, k, :) = idx_vec(idx_from_states(st, ops{k}, cfg));
        Gens(e, k, i4) = dr(k);
        gb_e = idx_vec(sim_truth_blur(st.truth, psf_sigma(k), cfg));
        tg = gt_e; tg(tb) = gb_e(tb);
        Gtgt(e, k, :) = tg;
    end
end
Err = abs(Gens - Gtgt);
SDmodRMS = reshape(sqrt(mean(Err.^2, 1, 'omitnan')), nk, ni);
SDmodQ95 = nan(nk, ni);
for k = 1:nk
    for i = 1:ni, SDmodQ95(k, i) = idx_quantile(Err(:, k, i), 0.95) / z; end
end
switch E.mod_stat
    case 'rms', SDmod = SDmodRMS;
    case 'q95', SDmod = SDmodQ95;
    otherwise, error('IdxUQ:modstat', 'Unknown cfg.e1.mod_stat "%s".', E.mod_stat);
end
SDmodNom = reshape(sqrt(mean((Gens - reshape(Gnom, 1, nk, ni)).^2, 1, 'omitnan')), nk, ni);
Bmod  = reshape(mean(Gens - Gtgt, 1, 'omitnan'), nk, ni);       % fixed model bias
SDerr = reshape(std(Gens - Gtgt, 0, 1, 'omitnan'), nk, ni);     % its spread
fprintf('E1 model-error ensemble: %d draws done\n', E.n_ens);
if cfg.run.save_figs
    fh = idx_fig(cfg, 'Position', [50 50 320*nk 560]);
    for k = 1:nk
        idx_show(RS{k}.pe_pix,  ops{k}, subplot(2, nk, k),      [ops{k}.name ': position error']);
        idx_show(RS{k}.res_pix, ops{k}, subplot(2, nk, nk + k), 'half-max radius');
    end
    runlog_savefig(R, fh, 'E1_resolution_maps');
end

% ---- scenarios (SNR varies fastest so recordings are reused) -------------
[SN, TH, MM] = ndgrid(E.snr_db, E.rot_deg, E.aspect_m);
SN = SN(:); TH = TH(:); MM = MM(:);
nsc = numel(SN); nr = E.n_outer;

P = nan(nsc, nk, nr, ni); Pbc = P; SDm = P; SDd = P; FAIL = nan(nsc, nk, nr);
Gres = nan(nsc, nk, ni); Gblur = Gres; Gtrue = nan(nsc, ni); mm_pct = nan(nsc, 1);
last_m = NaN; last_geo = [NaN NaN];

for sc = 1:nsc
    if MM(sc) ~= last_m
        fmdl_f = idx_make_fmdl(cfg.model.fine, cfg.model, MM(sc));
        mm = idx_shape_mismatch(fmdl_f, fmdl_inv);
        if MM(sc) == 0 && strcmp(cfg.model.fine, cfg.model.inv)
            warning('E1: data mesh = reconstruction mesh at m = 0 (inverse crime).');
        end
        last_m = MM(sc);
    end
    if ~isequal([MM(sc) TH(sc)], last_geo)
        rec = sim_recording(fmdl_f, cfg, TH(sc));
        D0  = rec.V - rec.vh;
        gres = nan(nk, ni); gblur = gres; tvres = cell(nk, 1);
        for k = 1:nk
            [g, ~, aux] = idx_from_frames(D0, ops{k}, cfg, rec.seg, rec.fs);
            gres(k, :) = idx_vec(g); tvres{k} = aux.tv;
            gblur(k, :) = idx_vec(sim_truth_blur(rec.truth, psf_sigma(k), cfg));
        end
        if sc == 1 && cfg.run.save_figs, example_figure(R, cfg, rec, ops, tvres); end
        last_geo = [MM(sc) TH(sc)];
    end
    Gtrue(sc, :) = idx_vec(rec.truth.g);
    Gres(sc, :, :) = reshape(gres, [1 nk ni]);
    Gblur(sc, :, :) = reshape(gblur, [1 nk ni]);
    mm_pct(sc) = mm;

    [sd_ch, Gn_true] = sim_noise_model(rec.V(:, rec.peak_frame) - rec.vh, cfg, SN(sc));
    for r = 1:nr
        D  = D0 + sd_ch .* randn(size(D0));
        Gn = pick_cov(D, rec, Gn_true, cfg);
        for k = 1:nk
            U = idx_uncertainty(D, ops{k}, cfg, rec.seg, rec.fs, Gn);
            P(sc, k, r, :)   = U.point;
            Pbc(sc, k, r, :) = U.point_bc;
            SDm(sc, k, r, :) = U.sd_mc;
            SDd(sc, k, r, :) = U.sd_delta;
            FAIL(sc, k, r)   = U.fail_frac;
        end
    end
    fprintf('E1 %d/%d  m=%.3f (1-IoU %.1f%%) rot=%g deg SNR=%g dB\n', ...
        sc, nsc, MM(sc), mm, TH(sc), SN(sc));
end

if strcmp(cfg.uq.sd_source, 'mc'), SD = SDm; else, SD = SDd; end

% ---- per scenario x method x index summary -------------------------------
COVres = nan(nsc, nk, ni); COVtrue = COVres; SDR = COVres; BIAS = COVres;
COVblur = COVres; COVres_bc = COVres; COVtrue_bc = COVres; COVblur_bc = COVres;
BIASresol = COVres; BIASmodel = COVres; COVtrue_mod = COVres; COVblur_mod = COVres;
COVtrue_shift = COVres; COVblur_shift = COVres; HWn = COVres; HWm = COVres; HWs = COVres;
rows = {};
for sc = 1:nsc
    for k = 1:nk
        for i = 1:ni
            p  = squeeze(P(sc, k, :, i)); s = squeeze(SD(sc, k, :, i));
            pb = squeeze(Pbc(sc, k, :, i));
            v  = ~isnan(p) & ~isnan(s) & ~isnan(pb);
            gr = Gres(sc, k, i); gt = Gtrue(sc, i); gb = Gblur(sc, k, i);
            COVres(sc, k, i)     = mean(abs(p(v) - gr) <= z * s(v));
            COVtrue(sc, k, i)    = mean(abs(p(v) - gt) <= z * s(v));
            COVblur(sc, k, i)    = mean(abs(p(v) - gb) <= z * s(v));
            COVres_bc(sc, k, i)  = mean(abs(pb(v) - gr) <= z * s(v));
            COVtrue_bc(sc, k, i) = mean(abs(pb(v) - gt) <= z * s(v));
            COVblur_bc(sc, k, i) = mean(abs(pb(v) - gb) <= z * s(v));
            st_ = sqrt(s(v).^2 + SDmod(k, i)^2);
            COVtrue_mod(sc, k, i) = mean(abs(p(v) - gt) <= z * st_);
            COVblur_mod(sc, k, i) = mean(abs(p(v) - gb) <= z * st_);
            ss_ = sqrt(s(v).^2 + SDerr(k, i)^2); ps_ = p(v) - Bmod(k, i);
            COVtrue_shift(sc, k, i) = mean(abs(ps_ - gt) <= z * ss_);
            COVblur_shift(sc, k, i) = mean(abs(ps_ - gb) <= z * ss_);
            HWn(sc, k, i) = z * mean(s(v)); HWm(sc, k, i) = z * mean(st_);
            HWs(sc, k, i) = z * mean(ss_);
            SDR(sc, k, i)     = std(p(v)) / mean(s(v));
            BIAS(sc, k, i)    = gr - gt;
            BIASresol(sc, k, i) = gb - gt;
            BIASmodel(sc, k, i) = gr - gb;
            row = struct('scenario', sc, 'aspect_m', MM(sc), 'mismatch_pct', mm_pct(sc), ...
                'rot_deg', TH(sc), 'snr_db', SN(sc), 'method', cfg.recon.methods{k}, ...
                'index', names{i}, 'g_true', gt, 'g_blur', gb, 'g_res', gr, ...
                'g_mean', mean(p(v)), 'g_mean_bc', mean(pb(v)), ...
                'emp_sd', std(p(v)), 'pred_sd_mc', mean(squeeze(SDm(sc, k, :, i)), 'omitnan'), ...
                'pred_sd_delta', mean(squeeze(SDd(sc, k, :, i)), 'omitnan'), ...
                'sd_ratio', SDR(sc, k, i), 'cov_res', COVres(sc, k, i), ...
                'cov_true', COVtrue(sc, k, i), 'cov_blur', COVblur(sc, k, i), ...
                'cov_res_bc', COVres_bc(sc, k, i), 'cov_true_bc', COVtrue_bc(sc, k, i), ...
                'cov_blur_bc', COVblur_bc(sc, k, i), 'sd_model', SDmod(k, i), ...
                'sd_model_nom', SDmodNom(k, i), ...
                'cov_true_mod', COVtrue_mod(sc, k, i), 'cov_blur_mod', COVblur_mod(sc, k, i), ...
                'b_mod', Bmod(k, i), 'sd_err', SDerr(k, i), ...
                'cov_true_shift', COVtrue_shift(sc, k, i), 'cov_blur_shift', COVblur_shift(sc, k, i), ...
                'hw_noise', HWn(sc, k, i), 'hw_mod', HWm(sc, k, i), 'hw_shift', HWs(sc, k, i), ...
                'bias_res', BIAS(sc, k, i), ...
                'bias_resol', BIASresol(sc, k, i), 'bias_model', BIASmodel(sc, k, i), ...
                'rmse_true', sqrt(mean((p(v) - gt).^2)), 'n_valid', nnz(v), ...
                'fail_frac', mean(FAIL(sc, k, :), 'omitnan'));
            rows{end+1} = row; %#ok<AGROW>
        end
    end
end
Tsum = struct2table([rows{:}]);
writetable(Tsum, fullfile(R.dir, 'E1_summary.csv'));

% ---- calibration on mild scenarios, test on the rest ---------------------
calib = MM <= E.calib_max_m & TH == 0;
test  = ~calib;
kappa = nan(nk, ni); cov_test_cal = kappa; cov_test_raw = kappa;
for k = 1:nk
    for i = 1:ni
        Zs = abs(reshape(P(:, k, :, i), nsc, nr) - Gtrue(:, i)) ./ reshape(SD(:, k, :, i), nsc, nr);
        zc = Zs(calib, :);
        kappa(k, i) = idx_quantile(zc(:), cfg.uq.level) / z;
        zt = Zs(test, :); zt = zt(~isnan(zt));
        if ~isempty(zt)
            cov_test_cal(k, i) = mean(zt <= z * kappa(k, i));
            cov_test_raw(k, i) = mean(zt <= z);
        end
    end
end

% ---- C5: coverage averaged over scenarios drawn from the mismatch prior ---
rsP = RandStream('mt19937ar', 'Seed', E.prior_seed);
pr_m  = E.ens_m_range(1)   + diff(E.ens_m_range)   * rand(rsP, E.n_prior, 1);
pr_th = E.ens_rot_range(1) + diff(E.ens_rot_range) * rand(rsP, E.n_prior, 1);
nq = E.n_prior * E.n_prior_rep;
HITmod = nan(nq, nk, ni); HITrms = HITmod; HITq95 = HITmod; HITnoise = HITmod;
HITshift = HITmod; PHWn = HITmod; PHWm = HITmod; PHWs = HITmod;
q = 0;
for t = 1:E.n_prior
    rec = sim_recording(idx_make_fmdl(cfg.model.fine, cfg.model, pr_m(t)), cfg, pr_th(t));
    D0  = rec.V - rec.vh;
    gt_t = idx_vec(rec.truth.g);
    TG = repmat(gt_t, nk, 1);
    for k = 1:nk
        gb_t = idx_vec(sim_truth_blur(rec.truth, psf_sigma(k), cfg));
        TG(k, tb) = gb_t(tb);
    end
    [sd_ch, Gn_true] = sim_noise_model(rec.V(:, rec.peak_frame) - rec.vh, cfg, E.snr_db(1));
    for r = 1:E.n_prior_rep
        q = q + 1;
        D  = D0 + sd_ch .* randn(size(D0));
        Gn = pick_cov(D, rec, Gn_true, cfg);
        for k = 1:nk
            U = idx_uncertainty(D, ops{k}, cfg, rec.seg, rec.fs, Gn);
            if strcmp(cfg.uq.sd_source, 'mc'), s = U.sd_mc; else, s = U.sd_delta; end
            p = U.point; e = abs(p - TG(k, :));     % U.point, U.sd_* are already row vectors
            ok = ~isnan(p) & ~isnan(s);
            h = @(sm) double(e <= z * sqrt(s.^2 + sm.^2));
            hm = h(SDmod(k, :)); hr = h(SDmodRMS(k, :)); hq = h(SDmodQ95(k, :)); hn = h(0 * s);
            ws = z * sqrt(s.^2 + SDerr(k, :).^2);
            hs = double(abs(p - Bmod(k, :) - TG(k, :)) <= ws);
            hm(~ok) = NaN; hr(~ok) = NaN; hq(~ok) = NaN; hn(~ok) = NaN; hs(~ok) = NaN;
            HITmod(q, k, :) = hm; HITrms(q, k, :) = hr; HITq95(q, k, :) = hq; HITnoise(q, k, :) = hn;
            HITshift(q, k, :) = hs;
            PHWn(q, k, :) = z * s; PHWm(q, k, :) = z * sqrt(s.^2 + SDmod(k, :).^2); PHWs(q, k, :) = ws;
        end
    end
    fprintf('E1 prior test %d/%d  m=%+.3f rot=%+.1f deg\n', t, E.n_prior, pr_m(t), pr_th(t));
end
CPmod   = reshape(mean(HITmod, 1, 'omitnan'), nk, ni);
CPrms   = reshape(mean(HITrms, 1, 'omitnan'), nk, ni);
CPq95   = reshape(mean(HITq95, 1, 'omitnan'), nk, ni);
CPnoise = reshape(mean(HITnoise, 1, 'omitnan'), nk, ni);
CPshift = reshape(mean(HITshift, 1, 'omitnan'), nk, ni);
PHn = reshape(mean(PHWn, 1, 'omitnan'), nk, ni);
PHm = reshape(mean(PHWm, 1, 'omitnan'), nk, ni);
PHs = reshape(mean(PHWs, 1, 'omitnan'), nk, ni);
CPdrawS = reshape(mean(reshape(HITshift, E.n_prior_rep, E.n_prior, nk, ni), 1, 'omitnan'), ...
                  E.n_prior, nk, ni);
% per-draw coverage, to see how uneven it is across the prior
CPdraw = reshape(mean(reshape(HITmod, E.n_prior_rep, E.n_prior, nk, ni), 1, 'omitnan'), ...
                 E.n_prior, nk, ni);
prow = {};
for k = 1:nk
    for i = 1:ni
        prow{end+1} = struct('method', cfg.recon.methods{k}, 'index', names{i}, ...
            'target', ifelse(tb(i), 'blur', 'true'), 'sd_model', SDmod(k, i), ...
            'cov_prior_mod', CPmod(k, i), 'cov_prior_rms', CPrms(k, i), ...
            'cov_prior_q95', CPq95(k, i), 'cov_prior_noise', CPnoise(k, i), ...
            'b_mod', Bmod(k, i), 'sd_err', SDerr(k, i), 'cov_prior_shift', CPshift(k, i), ...
            'hw_noise', PHn(k, i), 'hw_mod', PHm(k, i), 'hw_shift', PHs(k, i), ...
            'cov_draw_min_shift', min(CPdrawS(:, k, i)), ...
            'cov_draw_min', min(CPdraw(:, k, i)), ...
            'frac_draws_below_80', mean(CPdraw(:, k, i) < 0.8), ...
            'n_valid', nnz(~isnan(HITmod(:, k, i)))); %#ok<AGROW>
    end
end
writetable(struct2table([prow{:}]), fullfile(R.dir, 'E1_prior_coverage.csv'));

% ---- figures (only when cfg.run.save_figs) --------------------------------
if cfg.run.save_figs
    sel = TH == E.rot_deg(1) & SN == E.snr_db(1);
    plot_vs(R, cfg, mm_pct(sel), COVres(sel, :, :), COVtrue(sel, :, :), BIAS(sel, :, :), ...
        '1 - IoU shape mismatch (%)', 'E1_vs_mismatch');
    if numel(E.rot_deg) > 1
        sel = MM == E.aspect_m(1) & SN == E.snr_db(1);
        plot_vs(R, cfg, TH(sel), COVres(sel, :, :), COVtrue(sel, :, :), BIAS(sel, :, :), ...
            'belt rotation (deg)', 'E1_vs_rotation');
    end
    fh = idx_fig(cfg);
    bar(reshape(mean(SDR, 1, 'omitnan'), nk, ni)');
    set(gca, 'XTickLabel', names); ylabel('empirical SD / predicted SD');
    legend(cfg.recon.methods, 'Interpreter', 'none', 'Location', 'best'); yline(1, 'k--');
    title('C1: noise model check (1 = predicted SD is right)');
    runlog_savefig(R, fh, 'E1_sd_ratio');
end

% ---- outputs -------------------------------------------------------------
out = struct('P', P, 'Pbc', Pbc, 'SDm', SDm, 'SDd', SDd, 'Gres', Gres, 'Gtrue', Gtrue, ...
    'Gblur', Gblur, 'psf_sigma', psf_sigma, 'Gens', Gens, 'Gnom', Gnom, 'Gtgt', Gtgt, ...
    'SDmod', SDmod, 'SDmodRMS', SDmodRMS, 'SDmodQ95', SDmodQ95, 'SDmodNom', SDmodNom, ...
    'ens_m', ens_m, 'ens_th', ens_th, 'pr_m', pr_m, 'pr_th', pr_th, ...
    'CPmod', CPmod, 'CPrms', CPrms, 'CPq95', CPq95, 'CPnoise', CPnoise, 'CPdraw', CPdraw, ...
    'CPshift', CPshift, 'CPdrawS', CPdrawS, 'Bmod', Bmod, 'SDerr', SDerr, ...
    'PHn', PHn, 'PHm', PHm, 'PHs', PHs, ...
    'MM', MM, 'TH', TH, 'SN', SN, 'mm_pct', mm_pct, 'kappa', kappa, ...
    'cov_test_cal', cov_test_cal, 'cov_test_raw', cov_test_raw, 'names', {names}, ...
    'res_pe', res_pe, 'res_rad', res_rad, ...
    'methods', {cfg.recon.methods});
save(fullfile(R.dir, 'E1_results.mat'), '-struct', 'out');

metrics.index_order  = strjoin(names, ',');
metrics.primary_name = 'mean_cov_prior_shift';
metrics.primary_value = mean(CPshift(:), 'omitnan');
for k = 1:nk
    f = matlab.lang.makeValidName(cfg.recon.methods{k});
    metrics.(f).cov_res      = reshape(mean(COVres(:, k, :), 1, 'omitnan'), 1, ni);
    metrics.(f).cov_true     = reshape(mean(COVtrue(:, k, :), 1, 'omitnan'), 1, ni);
    metrics.(f).sd_ratio     = reshape(mean(SDR(:, k, :), 1, 'omitnan'), 1, ni);
    metrics.(f).max_abs_bias = reshape(max(abs(BIAS(:, k, :)), [], 1), 1, ni);
    metrics.(f).mean_bias_resol = reshape(mean(BIASresol(:, k, :), 1, 'omitnan'), 1, ni);
    metrics.(f).mean_bias_model = reshape(mean(BIASmodel(:, k, :), 1, 'omitnan'), 1, ni);
    metrics.(f).cov_blur     = reshape(mean(COVblur(:, k, :), 1, 'omitnan'), 1, ni);
    metrics.(f).cov_res_bc   = reshape(mean(COVres_bc(:, k, :), 1, 'omitnan'), 1, ni);
    metrics.(f).cov_true_bc  = reshape(mean(COVtrue_bc(:, k, :), 1, 'omitnan'), 1, ni);
    metrics.(f).cov_blur_bc  = reshape(mean(COVblur_bc(:, k, :), 1, 'omitnan'), 1, ni);
    metrics.(f).sd_model     = SDmod(k, :);
    metrics.(f).sd_model_nom = SDmodNom(k, :);
    metrics.(f).sd_model_rms = SDmodRMS(k, :);
    metrics.(f).sd_model_q95 = SDmodQ95(k, :);
    metrics.(f).cov_true_mod = reshape(mean(COVtrue_mod(:, k, :), 1, 'omitnan'), 1, ni);
    metrics.(f).cov_blur_mod = reshape(mean(COVblur_mod(:, k, :), 1, 'omitnan'), 1, ni);
    metrics.(f).cov_prior_mod   = CPmod(k, :);
    metrics.(f).cov_prior_rms   = CPrms(k, :);
    metrics.(f).cov_prior_q95   = CPq95(k, :);
    metrics.(f).cov_prior_noise = CPnoise(k, :);
    metrics.(f).cov_prior_shift = CPshift(k, :);
    metrics.(f).hw_prior_noise  = PHn(k, :);
    metrics.(f).hw_prior_mod    = PHm(k, :);
    metrics.(f).hw_prior_shift  = PHs(k, :);
    metrics.(f).b_mod           = Bmod(k, :);
    metrics.(f).sd_err          = SDerr(k, :);
    metrics.(f).cov_true_shift  = reshape(mean(COVtrue_shift(:, k, :), 1, 'omitnan'), 1, ni);
    metrics.(f).cov_blur_shift  = reshape(mean(COVblur_shift(:, k, :), 1, 'omitnan'), 1, ni);
    metrics.(f).cov_prior_draw_min = reshape(min(CPdraw(:, k, :), [], 1), 1, ni);
    metrics.(f).kappa        = kappa(k, :);
    metrics.(f).cov_test_raw = cov_test_raw(k, :);
    metrics.(f).cov_test_cal = cov_test_cal(k, :);
    metrics.(f).fail_frac    = mean(reshape(FAIL(:, k, :), [], 1), 'omitnan');
    metrics.(f).psf_pe_mean_p95     = res_pe(k, :);    % normalised units
    metrics.(f).psf_radius_mean_p95 = res_rad(k, :);
    metrics.(f).psf_sigma           = psf_sigma(k);
end
end

% =========================================================================
function Gn = pick_cov(D, rec, Gn_true, cfg)
switch cfg.uq.noise_cov
    case 'true',     Gn = Gn_true;
    case 'static',   Gn = idx_noise_cov(D, 'static', cfg.uq.shrink, double(rec.seg == 0));
    case '2nd_diff', Gn = idx_noise_cov(D, '2nd_diff', cfg.uq.shrink, rec.seg);
    otherwise, error('IdxUQ:noisecov', 'Unknown cfg.uq.noise_cov "%s".', cfg.uq.noise_cov);
end
end

function y = ifelse(c, a, b)
if c, y = a; else, y = b; end
end

function example_figure(R, cfg, rec, ops, tvres)
nk = numel(ops);
fh = idx_fig(cfg, 'Position', [50 50 300*(nk+1) 300]);
idx_show(rec.truth.tv, rec.truth.ops, subplot(1, nk+1, 1), 'true TV (fine grid)');
for k = 1:nk
    if ~isempty(tvres{k})
        idx_show(tvres{k}, ops{k}, subplot(1, nk+1, k+1), [ops{k}.name ' (noise-free)']);
    end
end
runlog_savefig(R, fh, 'E1_example_tv');
end

function plot_vs(R, cfg, x, CR, CT, B, xl, name)
names = idx_names(); ni = numel(names); nk = size(CR, 2);
[x, o] = sort(x);
fh = idx_fig(cfg, 'Position', [50 50 280*ni 720]);
for i = 1:ni
    subplot(3, ni, i);        plot(x, CR(o, :, i), '-o'); yline(cfg.uq.level, 'k--');
    title([names{i} ': cover g_{res}']); ylim([0 1]);
    subplot(3, ni, ni + i);   plot(x, CT(o, :, i), '-s'); yline(cfg.uq.level, 'k--');
    title([names{i} ': cover g_{true}']); ylim([0 1]);
    subplot(3, ni, 2*ni + i); plot(x, B(o, :, i), '-^'); yline(0, 'k--');
    title([names{i} ': bias g_{res} - g_{true}']); xlabel(xl);
end
legend(cfg.recon.methods(1:nk), 'Interpreter', 'none', 'Location', 'best');
runlog_savefig(R, fh, name);
end
