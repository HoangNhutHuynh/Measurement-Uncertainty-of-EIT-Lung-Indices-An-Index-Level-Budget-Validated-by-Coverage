function [out, metrics] = E2_sim_costa(cfg, R)
%E2_SIM_COSTA  Collapse / overdistension curves and crossing PEEP with intervals.
%   Simulated decremental PEEP trial: every lung element has a compliance
%   curve C_i(P) = w_i exp(-((P - Pbest_i)/width)^2), Pbest increasing from
%   ventral to dorsal. Tidal change at each step is proportional to C_i(P).
%   Claims tested
%   C5  intervals of CL(P), OD(P) and the crossing PEEP cover the noise-free
%       reconstructed value (cov_res) and the truth (cov_true)
%   Added: truth blurred to each method's mean PSF width (cov_blur), and
%   coverage of the bootstrap bias-corrected estimate 2*q - mean(MC) (*_bc).
%   Variants: every method is combined with every curve fit in
%   cfg.e2.costa_fits ('none', 'poly2', 'poly3', 'movmean3'; see idx_costa).
%   The fit smooths each pixel's compliance curve across PEEP before the
%   max is taken, targeting the noise-induced upward bias of Cmax. Each
%   variant is labelled '<method>|<fit>'. The truth always uses the exact
%   curves (no fit).
%   Model error (as in E1): an ensemble of n_ens noise-free recordings with
%   shape distortion m and belt rotation drawn from the E1 prior
%   (cfg.e1.ens_m_range / ens_rot_range, seed e2.ens_seed) gives per variant
%   and quantity the mean error b_mod and its SD sd_err against the TRUE
%   curves, and the RMS sd_model. Intervals
%     noise : q +- z*sd
%     mod   : q +- z*sqrt(sd^2 + sd_model^2)
%     shift : (q - b_mod) +- z*sqrt(sd^2 + sd_err^2)
%   are scored on the nominal scenario (aspect_m, rot 0) and, as the main
%   test, on n_prior new draws from the same prior (seed e2.prior_seed),
%   n_prior_rep noise realisations each -> E2_prior_coverage.csv.
%   Breaths are identical within a PEEP step (no jitter), so one breath is
%   solved per step and repeated: same data as before, 1/n_breaths the cost.
%   The real-data counterpart (cg-2012-ards-recruitment) is not in this
%   package yet - see README.
%
%   Author: Hoang Nhut Huynh

E = cfg.e2; S = cfg.sim;
z = idx_z(cfg.uq.level);
peep = E.peep(:)'; K = numel(peep);
nq = 2*K + 1;

fmdl_inv = idx_make_fmdl(cfg.model.inv, cfg.model, 0);
fmdl_f   = idx_make_fmdl(cfg.model.fine, cfg.model, E.aspect_m);
nk = numel(cfg.recon.methods);
ops = cell(nk, 1);
for k = 1:nk, ops{k} = idx_make_ops(cfg.recon.methods{k}, fmdl_inv, cfg); end

% ---- data generation -----------------------------------------------------
nb = round(60 / S.rr * S.fs);
[D0, C_el] = e2_record(fmdl_f, cfg, 0);
seg = repmat({ones(1, nb * E.n_breaths)}, 1, K);
fprintf('E2 data: %d PEEP steps done\n', K);

% ---- truth on the fine pixel grid ----------------------------------------
[qt, G, Ct] = e2_truth(fmdl_f, cfg, 0);
CLt = qt(1:K); ODt = qt(K+1:2*K); Xt = qt(nq);

% truth at the resolution of each method (Gaussian with the PSF half-max radius)
xi = G.xn(G.inside); yi = G.yn(G.inside);
qb = nan(nk, nq); psf_sigma = nan(nk, 1);
for k = 1:nk
    RS = idx_resolution_maps(ops{k});
    psf_sigma(k) = mean(RS.res_elem, 'omitnan') / sqrt(2 * log(2));
    Kb = exp(-((xi - xi').^2 + (yi - yi').^2) / (2 * psf_sigma(k)^2));
    Kb = Kb ./ sum(Kb, 1);
    [CLb, ODb, Xb] = idx_costa(Kb * Ct, peep, cfg.index.costa_roi_frac);
    qb(k, :) = [CLb, ODb, Xb];
end

% ---- variants: method x curve fit -----------------------------------------
fits = E.costa_fits; nf = numel(fits);
nv = nk * nf;
vk = repelem((1:nk)', nf); vf = repmat((1:nf)', nk, 1);
vname = arrayfun(@(v) sprintf('%s|%s', cfg.recon.methods{vk(v)}, fits{vf(v)}), ...
                 (1:nv)', 'UniformOutput', false);
qbv = qb(vk, :);                                   % blurred truth per variant

% ---- noise model ---------------------------------------------------------
[~, kmax] = max(sum(C_el, 1));
[sd_ch, Gn_true] = sim_noise_model(D0{kmax}(:, floor(nb/2) + 1), cfg, E.snr_db);
lab = repelem(1:K, cellfun(@(d) size(d, 2), D0));

Qres = nan(nv, nq); Q = nan(nv, E.n_outer, nq); QS = Q; Qbc = Q;
for k = 1:nk
    C0 = compliance_from(D0, ops{k}, cfg, seg, E.dp);
    for f = 1:nf
        Qres((k - 1) * nf + f, :) = costa_vec(C0, peep, cfg, fits{f});
    end
end
for r = 1:E.n_outer
    Dn = cellfun(@(d) d + sd_ch .* randn(size(d)), D0, 'UniformOutput', false);
    if strcmp(cfg.uq.noise_cov, 'true')
        Gn = Gn_true;
    else                                   % no static frames in E2
        Gn = idx_noise_cov([Dn{:}], '2nd_diff', cfg.uq.shrink, lab);
    end
    L = idx_sqrtm(Gn);
    for k = 1:nk
        [q0, s0, qc0] = e2_uq(Dn, ops{k}, cfg, seg, peep, fits, L);
        ix = (k - 1) * nf + (1:nf);
        Q(ix, r, :) = q0; QS(ix, r, :) = s0; Qbc(ix, r, :) = qc0;
    end
    fprintf('E2 rep %d/%d\n', r, E.n_outer);
end

% ---- model-error ensemble (noise-free, truth target) ---------------------
P1 = cfg.e1;                                        % same mismatch prior as E1
rsE = RandStream('mt19937ar', 'Seed', E.ens_seed);
ens_m  = P1.ens_m_range(1)   + diff(P1.ens_m_range)   * rand(rsE, E.n_ens, 1);
ens_th = P1.ens_rot_range(1) + diff(P1.ens_rot_range) * rand(rsE, E.n_ens, 1);
Err = nan(E.n_ens, nv, nq);
for e = 1:E.n_ens
    fe = idx_make_fmdl(cfg.model.fine, cfg.model, ens_m(e));
    De = e2_record(fe, cfg, ens_th(e));
    qe = e2_truth(fe, cfg, ens_th(e));
    for k = 1:nk
        C0 = compliance_from(De, ops{k}, cfg, seg, E.dp);
        for f = 1:nf
            Err(e, (k - 1) * nf + f, :) = costa_vec(C0, peep, cfg, fits{f}) - qe;
        end
    end
    fprintf('E2 ensemble %d/%d  m=%+.3f rot=%+.1f deg\n', e, E.n_ens, ens_m(e), ens_th(e));
end
Bmod  = reshape(mean(Err, 1, 'omitnan'), nv, nq);
SDerr = reshape(std(Err, 0, 1, 'omitnan'), nv, nq);
SDmod = reshape(sqrt(mean(Err.^2, 1, 'omitnan')), nv, nq);

% ---- coverage ------------------------------------------------------------
cov_res = nan(nv, nq); cov_true = cov_res; cov_blur = cov_res;
cov_res_bc = cov_res; cov_true_bc = cov_res; cov_blur_bc = cov_res;
cov_true_mod = cov_res; cov_true_shift = cov_res; hw_n = cov_res; hw_m = cov_res; hw_s = cov_res;
for v = 1:nv
    for j = 1:nq
        q = squeeze(Q(v, :, j))'; s = squeeze(QS(v, :, j))'; qc = squeeze(Qbc(v, :, j))';
        ok = ~isnan(q) & ~isnan(s) & ~isnan(qc);
        cov_res(v, j)     = mean(abs(q(ok)  - Qres(v, j)) <= z * s(ok));
        cov_true(v, j)    = mean(abs(q(ok)  - qt(j))      <= z * s(ok));
        cov_blur(v, j)    = mean(abs(q(ok)  - qbv(v, j))  <= z * s(ok));
        cov_res_bc(v, j)  = mean(abs(qc(ok) - Qres(v, j)) <= z * s(ok));
        cov_true_bc(v, j) = mean(abs(qc(ok) - qt(j))      <= z * s(ok));
        cov_blur_bc(v, j) = mean(abs(qc(ok) - qbv(v, j))  <= z * s(ok));
        wm = z * sqrt(s(ok).^2 + SDmod(v, j)^2); ws = z * sqrt(s(ok).^2 + SDerr(v, j)^2);
        cov_true_mod(v, j)   = mean(abs(q(ok) - qt(j)) <= wm);
        cov_true_shift(v, j) = mean(abs(q(ok) - Bmod(v, j) - qt(j)) <= ws);
        hw_n(v, j) = z * mean(s(ok)); hw_m(v, j) = mean(wm); hw_s(v, j) = mean(ws);
    end
end

% ---- prior test: new scenarios from the mismatch prior, with noise -------
rsP = RandStream('mt19937ar', 'Seed', E.prior_seed);
pr_m  = P1.ens_m_range(1)   + diff(P1.ens_m_range)   * rand(rsP, E.n_prior, 1);
pr_th = P1.ens_rot_range(1) + diff(P1.ens_rot_range) * rand(rsP, E.n_prior, 1);
nt = E.n_prior * E.n_prior_rep;
Hn = nan(nt, nv, nq); Hm = Hn; Hs = Hn; Wn = Hn; Wm = Hn; Ws = Hn;
t = 0;
for d = 1:E.n_prior
    fd = idx_make_fmdl(cfg.model.fine, cfg.model, pr_m(d));
    [Dd, Cd] = e2_record(fd, cfg, pr_th(d));
    qd = e2_truth(fd, cfg, pr_th(d));
    [~, km] = max(sum(Cd, 1));
    [sdd, Gnd] = sim_noise_model(Dd{km}(:, floor(nb/2) + 1), cfg, E.snr_db);
    for r = 1:E.n_prior_rep
        t = t + 1;
        Dn = cellfun(@(x) x + sdd .* randn(size(x)), Dd, 'UniformOutput', false);
        if strcmp(cfg.uq.noise_cov, 'true'), Gn = Gnd;
        else, Gn = idx_noise_cov([Dn{:}], '2nd_diff', cfg.uq.shrink, lab);
        end
        L = idx_sqrtm(Gn);
        for k = 1:nk
            [q0, s0] = e2_uq(Dn, ops{k}, cfg, seg, peep, fits, L);
            ix = (k - 1) * nf + (1:nf);
            wn = z * s0; wm = z * sqrt(s0.^2 + SDmod(ix, :).^2);
            ws = z * sqrt(s0.^2 + SDerr(ix, :).^2);
            ok = ~isnan(q0) & ~isnan(s0) & ~isnan(qd);
            hn = double(abs(q0 - qd) <= wn); hm = double(abs(q0 - qd) <= wm);
            hs = double(abs(q0 - Bmod(ix, :) - qd) <= ws);
            hn(~ok) = NaN; hm(~ok) = NaN; hs(~ok) = NaN;
            Hn(t, ix, :) = hn; Hm(t, ix, :) = hm; Hs(t, ix, :) = hs;
            Wn(t, ix, :) = wn; Wm(t, ix, :) = wm; Ws(t, ix, :) = ws;
        end
    end
    fprintf('E2 prior test %d/%d  m=%+.3f rot=%+.1f deg\n', d, E.n_prior, pr_m(d), pr_th(d));
end
avg = @(H) reshape(mean(H, 1, 'omitnan'), nv, nq);
CPn = avg(Hn); CPm = avg(Hm); CPs = avg(Hs); PWn = avg(Wn); PWm = avg(Wm); PWs = avg(Ws);
iC = 1:2*K; iX = nq;

% ---- table of every curve point (always written) -------------------------
qn = [arrayfun(@(p) sprintf('CL@%g', p), peep, 'UniformOutput', false), ...
      arrayfun(@(p) sprintf('OD@%g', p), peep, 'UniformOutput', false), {'Pcross'}];
rows = {};
for v = 1:nv
    for j = 1:nq
        rows{end+1} = struct('variant', vname{v}, 'method', cfg.recon.methods{vk(v)}, ...
            'fit', fits{vf(v)}, 'quantity', qn{j}, ...
            'g_true', qt(j), 'g_blur', qbv(v, j), 'g_res', Qres(v, j), ...
            'g_mean', mean(Q(v, :, j), 'omitnan'), 'g_mean_bc', mean(Qbc(v, :, j), 'omitnan'), ...
            'emp_sd', std(Q(v, :, j), 'omitnan'), 'pred_sd', mean(QS(v, :, j), 'omitnan'), ...
            'rmse_true', sqrt(mean((Q(v, :, j) - qt(j)).^2, 'omitnan')), ...
            'cov_res', cov_res(v, j), 'cov_true', cov_true(v, j), 'cov_blur', cov_blur(v, j), ...
            'cov_res_bc', cov_res_bc(v, j), 'cov_true_bc', cov_true_bc(v, j), ...
            'cov_blur_bc', cov_blur_bc(v, j), ...
            'b_mod', Bmod(v, j), 'sd_err', SDerr(v, j), 'sd_model', SDmod(v, j), ...
            'cov_true_mod', cov_true_mod(v, j), 'cov_true_shift', cov_true_shift(v, j), ...
            'hw_noise', hw_n(v, j), 'hw_mod', hw_m(v, j), 'hw_shift', hw_s(v, j)); %#ok<AGROW>
    end
end
writetable(struct2table([rows{:}]), fullfile(R.dir, 'E2_summary.csv'));
prow = {};
for v = 1:nv
    for j = 1:nq
        prow{end+1} = struct('variant', vname{v}, 'method', cfg.recon.methods{vk(v)}, ...
            'fit', fits{vf(v)}, 'quantity', qn{j}, 'b_mod', Bmod(v, j), ...
            'sd_err', SDerr(v, j), 'sd_model', SDmod(v, j), ...
            'cov_prior_noise', CPn(v, j), 'cov_prior_mod', CPm(v, j), ...
            'cov_prior_shift', CPs(v, j), 'hw_noise', PWn(v, j), ...
            'hw_mod', PWm(v, j), 'hw_shift', PWs(v, j), ...
            'n_valid', nnz(~isnan(Hm(:, v, j)))); %#ok<AGROW>
    end
end
writetable(struct2table([prow{:}]), fullfile(R.dir, 'E2_prior_coverage.csv'));

% ---- figure: curves with one noisy replicate and its interval -------------
if cfg.run.save_figs
    fh = idx_fig(cfg, 'Position', [50 50 420*nv 380]);
    for k = 1:nv
        subplot(1, nv, k); hold on;
        plot(peep, CLt, 'k-', peep, ODt, 'k--', 'LineWidth', 1.5);
        plot(peep, Qres(k, 1:K), 'b-', peep, Qres(k, K+1:2*K), 'b--');
        q1 = squeeze(Q(k, 1, :))'; s1 = squeeze(QS(k, 1, :))';
        errorbar(peep, q1(1:K), z*s1(1:K), 'r.'); errorbar(peep, q1(K+1:2*K), z*s1(K+1:2*K), 'm.');
        xlabel('PEEP (cmH_2O)'); ylabel('%'); title(vname{k}, 'Interpreter', 'none');
        legend({'CL true', 'OD true', 'CL res', 'OD res', 'CL rep1 \pm z sd', 'OD rep1 \pm z sd'}, ...
            'Location', 'best');
    end
    runlog_savefig(R, fh, 'E2_costa_curves');
end

out = struct('peep', peep, 'qt', qt, 'qb', qbv, 'psf_sigma', psf_sigma, 'Qres', Qres, ...
    'Q', Q, 'Qbc', Qbc, 'QS', QS, 'cov_res', cov_res, 'cov_true', cov_true, ...
    'cov_blur', cov_blur, 'cov_res_bc', cov_res_bc, 'cov_true_bc', cov_true_bc, ...
    'cov_blur_bc', cov_blur_bc, 'variants', {vname}, 'fits', {fits}, ...
    'Err', Err, 'ens_m', ens_m, 'ens_th', ens_th, 'Bmod', Bmod, 'SDerr', SDerr, ...
    'SDmod', SDmod, 'pr_m', pr_m, 'pr_th', pr_th, 'CPn', CPn, 'CPm', CPm, 'CPs', CPs, ...
    'PWn', PWn, 'PWm', PWm, 'PWs', PWs, ...
    'Hn', Hn, 'Hm', Hm, 'Hs', Hs, 'vk', vk, 'qnames', {qn}, 'n_prior_rep', E.n_prior_rep, ...
    'methods', {cfg.recon.methods});
% Hn/Hm/Hs (cases x variants x quantities, case = (draw-1)*n_prior_rep + rep)
% are kept for the cluster bootstrap of A1_cluster_ci (review M1, 2026-11-23).
save(fullfile(R.dir, 'E2_results.mat'), '-struct', 'out');

metrics.true_cross_peep = Xt;
metrics.primary_name  = 'best_cov_prior_shift_curve';
cps = mean(CPs(:, iC), 2, 'omitnan');
[metrics.primary_value, vbest] = max(cps);
metrics.best_variant = vname{vbest};
cvt = mean(cov_true(:, iC), 2, 'omitnan');
for v = 1:nv
    f = matlab.lang.makeValidName(strrep(vname{v}, '|', '__'));
    rm = sqrt(mean((Q(v, :, iC) - reshape(qt(iC), 1, 1, [])).^2, [2 3], 'omitnan'));
    metrics.(f).cov_res_curve     = mean(cov_res(v, iC), 'omitnan');
    metrics.(f).cov_true_curve    = cvt(v);
    metrics.(f).cov_true_bc_curve = mean(cov_true_bc(v, iC), 'omitnan');
    metrics.(f).rmse_true_curve   = rm;
    metrics.(f).cov_res_cross     = cov_res(v, iX);
    metrics.(f).cov_true_cross    = cov_true(v, iX);
    metrics.(f).res_cross_peep    = Qres(v, iX);
    metrics.(f).mean_cross_peep   = mean(Q(v, :, iX), 'omitnan');
    metrics.(f).mean_sd_cross     = mean(QS(v, :, iX), 'omitnan');
    metrics.(f).blur_cross_peep   = qbv(v, iX);
    metrics.(f).cov_prior_noise_curve = mean(CPn(v, iC), 'omitnan');
    metrics.(f).cov_prior_mod_curve   = mean(CPm(v, iC), 'omitnan');
    metrics.(f).cov_prior_shift_curve = mean(CPs(v, iC), 'omitnan');
    metrics.(f).cov_prior_noise_cross = CPn(v, iX);
    metrics.(f).cov_prior_mod_cross   = CPm(v, iX);
    metrics.(f).cov_prior_shift_cross = CPs(v, iX);
    metrics.(f).hw_prior_mod_curve    = mean(PWm(v, iC), 'omitnan');
    metrics.(f).hw_prior_shift_curve  = mean(PWs(v, iC), 'omitnan');
    metrics.(f).hw_prior_mod_cross    = PWm(v, iX);
    metrics.(f).hw_prior_shift_cross  = PWs(v, iX);
    metrics.(f).b_mod_cross           = Bmod(v, iX);
end
end

% =========================================================================
function [D0, C_el] = e2_record(fmdl_f, cfg, theta)
% noise-free decremental PEEP recording; one breath per step, repeated
E = cfg.e2; S = cfg.sim; peep = E.peep(:)'; K = numel(peep);
[an, sig0] = sim_element_anatomy(fmdl_f, cfg, theta);
C_el = sim_compliance(an, peep, E) .* an.lung;
cs = E.tidal / max(C_el(:));
nb = round(60 / S.rr * S.fs);
wave = 0.5 * (1 - cos(2 * pi * (0:nb-1) / nb));
img = mk_image(fmdl_f, sig0);
v = fwd_solve(img); vh = v.meas; M = numel(vh);
D0 = cell(1, K);
for j = 1:K
    V = zeros(M, nb);
    for t = 1:nb
        img.elem_data = sig0 - S.sigma_lung * (cs * C_el(:, j) * wave(t) + ...
            E.aer_per_cmH2O * (peep(j) - min(peep)) * an.lung);
        v = fwd_solve(img); V(:, t) = v.meas;
    end
    D0{j} = repmat(V - vh, 1, E.n_breaths);
end
end

function [qt, G, Ct] = e2_truth(fmdl_f, cfg, theta)
% exact CL/OD curves and crossing PEEP on the fine pixel grid
E = cfg.e2; peep = E.peep(:)';
G  = idx_grid_map(fmdl_f, cfg.grid.npix);
sz = G.bbox(2, :) - G.bbox(1, :);
at = sim_anatomy(G.xn(G.inside), G.yn(G.inside), sz, cfg, theta);
Ct = sim_compliance(at, peep, E) .* at.lung;
[CLt, ODt, Xt] = idx_costa(Ct, peep, cfg.index.costa_roi_frac);
qt = [CLt, ODt, Xt];
end

function [Q0, QS0, QB0] = e2_uq(Dn, ops, cfg, seg, peep, fits, L)
% point estimate, MC SD and bias-corrected estimate for every curve fit
nf = numel(fits); nq = 2 * numel(peep) + 1;
Cn = compliance_from(Dn, ops, cfg, seg, cfg.e2.dp);
Smc = nan(cfg.uq.n_mc, nq, nf);
for s = 1:cfg.uq.n_mc
    Ds = cellfun(@(d) d + L * randn(size(d)), Dn, 'UniformOutput', false);
    Cs = compliance_from(Ds, ops, cfg, seg, cfg.e2.dp);
    for f = 1:nf, Smc(s, :, f) = costa_vec(Cs, peep, cfg, fits{f}); end
end
Q0 = nan(nf, nq); QS0 = Q0; QB0 = Q0;
for f = 1:nf
    Q0(f, :)  = costa_vec(Cn, peep, cfg, fits{f});
    QS0(f, :) = std(Smc(:, :, f), 0, 1, 'omitnan');
    QB0(f, :) = 2 * Q0(f, :) - mean(Smc(:, :, f), 1, 'omitnan');
end
end

function C = compliance_from(Dc, ops, cfg, seg, dp)
% pixel compliance (tidal image / driving pressure) at every PEEP step
K = numel(Dc);
C = nan(nnz(ops.inside), K);
for j = 1:K
    [~, ~, aux] = idx_from_frames(Dc{j}, ops, cfg, seg{j}, cfg.sim.fs);
    if isempty(aux.tv), C = []; return; end
    C(:, j) = aux.tv / dp;
end
end

function q = costa_vec(C, peep, cfg, fit)
if isempty(C), q = nan(1, 2*numel(peep) + 1); return; end
[CL, OD, X] = idx_costa(C, peep, cfg.index.costa_roi_frac, fit);
q = [CL, OD, X];
end
