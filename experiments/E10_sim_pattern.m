function [out, metrics] = E10_sim_pattern(cfg, R)
%E10_SIM_PATTERN  Coverage when the ventilation pattern is unknown (review C1, M1, M3).
%   E1 drew only the geometry (shape distortion m, belt rotation) and kept
%   the ventilation pattern, the EELI pattern and the lung / heart outlines
%   fixed in the ensemble AND in the test draws. E10 repeats the prior test
%   with a random pattern in every test draw (idx_draw_pattern, prior
%   cfg.e10.pattern) and compares interval variants:
%     noise    g +- z*s_n
%     modF     g +- z*sqrt(s_n^2 + s_rms^2)          ensemble F: pattern fixed (= E1)
%     shiftF   (g - b) +- z*sqrt(s_n^2 + s_err^2)    ensemble F
%     modP     as modF,   ensemble P: pattern random (same geometry draws)
%     shiftP   as shiftF, ensemble P
%     cal      a + c*g +- z*sqrt(c^2 s_n^2 + s_cal^2) value-dependent bias:
%              target = a + c*g_noisefree + e fitted on ensemble P
%   C1: shiftF on random-pattern tests shows how far the published interval
%       falls when the pattern is not known; shiftP / cal show whether a
%       pattern prior or a value-dependent bias restores coverage.
%   M3: within-subject coverage. Every test draw has a second state B in
%       the same geometry with a changed pattern (vd_grad + d, patch_sd * f,
%       cfg.e10.contrast). Gain model k = sum(dh.dt)/sum(dt^2) per ensemble-P
%       draw over n_contrast random contrasts; intervals for D = gB - gA:
%         dnoise   D +- z*s12
%         dabs     D +- z*sqrt(s12^2 + 2*s_err^2)     (two absolute intervals)
%         ddiff    D/k +- z*sqrt((s12/k)^2 + (D*s_k/k^2)^2 + (s_res/k)^2)
%       Indices GI (blurred target), CoV, RL.
%   M1: coverage CIs by a cluster bootstrap over test draws (the noise
%       realisations of one draw share its model error), cfg.e10.n_boot.
%   Misspecified prior (study map C3): optional cfg.e10 fields
%     test_m_range, test_rot_range   geometry prior of the TEST draws
%     test_pattern, test_contrast    pattern / second-state prior of the TEST draws
%   default to the ensemble values (P1.ens_m_range, P1.ens_rot_range,
%   E.pattern, E.contrast). ens_from = folder of an earlier E10 run: its
%   ensemble terms are loaded (same methods required) and the ensemble loop
%   is skipped. When the test prior is wider, E10_prior_coverage_inout.csv
%   and E10_diff_coverage_inout.csv split the coverage into test draws that
%   lie inside / outside the ensemble prior.
%   Outputs: E10_ensemble.csv, E10_prior_coverage.csv, E10_diff_coverage.csv,
%   E10_results.mat (per-draw hits kept for later analysis).
%
%   Author: Hoang Nhut Huynh

E  = cfg.e10; P1 = cfg.e1;
z  = idx_z(cfg.uq.level);
names = idx_names(); ni = numel(names);
tb = logical(P1.mod_target_blur(:)');
qd = find(ismember(names, E.diff_indices)); nd = numel(qd);
tm = getopt(E, 'test_m_range', P1.ens_m_range);
tr = getopt(E, 'test_rot_range', P1.ens_rot_range);
tp = getopt(E, 'test_pattern', E.pattern);
tc = getopt(E, 'test_contrast', E.contrast);
ens_from = getopt(E, 'ens_from', '');

methods = E.methods; nk = numel(methods);
fmdl_inv = idx_make_fmdl(cfg.model.inv, cfg.model, 0);
ops = cell(nk, 1); psf = nan(nk, 1);
for k = 1:nk
    ops{k} = idx_make_ops(methods{k}, fmdl_inv, cfg);
    RS = idx_resolution_maps(ops{k});
    psf(k) = mean(RS.res_elem, 'omitnan') / sqrt(2 * log(2));
end

% ---- ensembles: same geometry draws, pattern fixed (F) or random (P) -----
if ~isempty(ens_from)
    S = load(fullfile(ens_from, 'E10_results.mat'), 'methods', 'names', 'psf', 'em', 'et', ...
        'BF', 'SF', 'RF', 'BP', 'SP', 'RP', 'Ca', 'Cc', 'Cs', 'Km', 'Ks', 'Kr', 'ErrF', 'ErrP');
    if ~isequal(S.methods, methods) || ~isequal(S.names, names)
        error('IdxUQ:ensfrom', 'E10: methods / indices of %s differ from cfg.e10.', ens_from);
    end
    if max(abs(S.psf(:) - psf(:))) > 1e-6 * max(abs(psf(:)))
        warning('IdxUQ:ensfrom', 'E10: PSF widths differ from the saved run (model changed?).');
    end
    em = S.em; et = S.et; ErrF = S.ErrF; ErrP = S.ErrP;
    BF = S.BF; SF = S.SF; RF = S.RF; BP = S.BP; SP = S.SP; RP = S.RP;
    Ca = S.Ca; Cc = S.Cc; Cs = S.Cs; Km = S.Km; Ks = S.Ks; Kr = S.Kr;
    fprintf('E10: ensemble terms loaded from %s\n', ens_from);
else
rsG = RandStream('mt19937ar', 'Seed', E.ens_seed);
em = P1.ens_m_range(1)   + diff(P1.ens_m_range)   * rand(rsG, E.n_ens, 1);
et = P1.ens_rot_range(1) + diff(P1.ens_rot_range) * rand(rsG, E.n_ens, 1);
rsP = RandStream('mt19937ar', 'Seed', E.ens_pat_seed);
ErrF = nan(E.n_ens, nk, ni); ErrP = ErrF; GhP = ErrF; TgP = ErrF;
i4 = find(strcmp(names, 'dEELI_rel'));
Dh = nan(E.n_ens, E.n_contrast, nk, nd); Dt = Dh;
for e = 1:E.n_ens
    fF = idx_make_fmdl(cfg.model.fine, cfg.model, em(e));
    stF = sim_states(fF, cfg, et(e));
    cP  = idx_draw_pattern(cfg, rsP, E.pattern);
    stP = sim_states(fF, cP, et(e));
    dF = sim_eeli_rec(fF, cfg, et(e), ops);         % dEELI_rel as the test estimates it (P0-02)
    dP = sim_eeli_rec(fF, cP,  et(e), ops);
    cB = cell(1, E.n_contrast); stB = cB;
    for j = 1:E.n_contrast
        cB{j} = draw_contrast(cP, rsP, E.contrast);
        stB{j} = sim_states(fF, cB{j}, et(e));
    end
    for k = 1:nk
        [gF, tF] = noisefree(stF, ops{k}, psf(k), cfg, tb);
        [gP, tP] = noisefree(stP, ops{k}, psf(k), cP, tb);
        gF(i4) = dF(k); gP(i4) = dP(k);
        ErrF(e, k, :) = gF - tF; ErrP(e, k, :) = gP - tP;
        GhP(e, k, :) = gP; TgP(e, k, :) = tP;
        for j = 1:E.n_contrast
            [gB, tBj] = noisefree(stB{j}, ops{k}, psf(k), cB{j}, tb);
            Dh(e, j, k, :) = gB(qd) - gP(qd); Dt(e, j, k, :) = tBj(qd) - tP(qd);
        end
    end
    if mod(e, 10) == 0, fprintf('E10 ensemble %d/%d\n', e, E.n_ens); end
end
st2 = @(X, f) reshape(f(X), nk, ni);
BF = st2(ErrF, @(X) mean(X, 1, 'omitnan')); SF = st2(ErrF, @(X) std(X, 0, 1, 'omitnan'));
RF = st2(ErrF, @(X) sqrt(mean(X.^2, 1, 'omitnan')));
BP = st2(ErrP, @(X) mean(X, 1, 'omitnan')); SP = st2(ErrP, @(X) std(X, 0, 1, 'omitnan'));
RP = st2(ErrP, @(X) sqrt(mean(X.^2, 1, 'omitnan')));
Ca = nan(nk, ni); Cc = Ca; Cs = Ca;                   % target = a + c*g + e
for k = 1:nk
    for i = 1:ni
        x = GhP(:, k, i); y = TgP(:, k, i); v = ~isnan(x) & ~isnan(y);
        X = [ones(nnz(v), 1), x(v)]; b = X \ y(v);
        Ca(k, i) = b(1); Cc(k, i) = b(2);
        Cs(k, i) = std(y(v) - X * b) * sqrt((nnz(v) - 1) / max(1, nnz(v) - 2));
    end
end
Km = nan(nk, nd); Ks = Km; Kr = Km;
for k = 1:nk
    for i = 1:nd
        h = Dh(:, :, k, i); t = Dt(:, :, k, i);
        kk = sum(h .* t, 2, 'omitnan') ./ sum(t.^2, 2, 'omitnan');
        Km(k, i) = mean(kk, 'omitnan'); Ks(k, i) = std(kk, 'omitnan');
        Kr(k, i) = std(reshape(h - kk .* t, [], 1), 'omitnan');
    end
end
end   % ensemble
erows = {};
for k = 1:nk
    for i = 1:ni
        id = find(qd == i);
        if isempty(id), km = NaN; ks = NaN; kr = NaN; else, km = Km(k, id); ks = Ks(k, id); kr = Kr(k, id); end
        erows{end+1} = struct('method', methods{k}, 'index', names{i}, ...
            'b_mod_F', BF(k, i), 's_err_F', SF(k, i), 's_rms_F', RF(k, i), ...
            'b_mod_P', BP(k, i), 's_err_P', SP(k, i), 's_rms_P', RP(k, i), ...
            'cal_a', Ca(k, i), 'cal_c', Cc(k, i), 's_cal', Cs(k, i), ...
            'k_mean', km, 'k_sd', ks, 's_res', kr); %#ok<AGROW>
    end
end
writetable(struct2table([erows{:}]), fullfile(R.dir, 'E10_ensemble.csv'));

% ---- prior test: geometry AND pattern drawn independently of the ensemble
rsT = RandStream('mt19937ar', 'Seed', E.prior_seed);
pm = tm(1) + diff(tm) * rand(rsT, E.n_prior, 1);
pt = tr(1) + diff(tr) * rand(rsT, E.n_prior, 1);
rsQ = RandStream('mt19937ar', 'Seed', E.prior_pat_seed);
iv = {'noise', 'modF', 'shiftF', 'modP', 'shiftP', 'cal'}; nv = numel(iv);
dv = {'dnoise', 'dabs', 'ddiff'}; ndv = numel(dv);
nr = E.n_prior_rep;
pat = nan(E.n_prior, 4); inP = true(E.n_prior, 1);   % vd_grad left_factor patch_sd eeli_grad
H  = nan(E.n_prior, nr, nk, ni, nv);  W  = H;
HD = nan(E.n_prior, nr, nk, nd, ndv); WD = HD;
PA = nan(E.n_prior, nr, nk, ni); PB = PA; SA = PA; SB = PA;   % per-case points and noise SDs
TGA = nan(E.n_prior, nk, ni); TGB = TGA;                      % targets of states A and B
for t = 1:E.n_prior
    fd = idx_make_fmdl(cfg.model.fine, cfg.model, pm(t));
    cA = idx_draw_pattern(cfg, rsQ, tp);
    cB = draw_contrast(cA, rsQ, tc);
    pat(t, :) = [cA.sim.vd_grad, cA.sim.left_factor, cA.sim.patch_sd, cA.sim.eeli_grad];
    inP(t) = in_prior(pm(t), pt(t), cA, cB, cfg, P1, E);
    case_rng(E, t, 0, 0, 1); rA = sim_recording(fd, cA, pt(t));
    case_rng(E, t, 0, 0, 2); rB = sim_recording(fd, cB, pt(t));
    D0A = rA.V - rA.vh; D0B = rB.V - rB.vh;
    TA = nan(nk, ni); TB = TA;
    for k = 1:nk
        TA(k, :) = target(rA.truth, psf(k), cA, tb);
        TB(k, :) = target(rB.truth, psf(k), cB, tb);
    end
    TGA(t, :, :) = TA; TGB(t, :, :) = TB;
    [sd_ch, Gtrue] = sim_noise_model(rA.V(:, rA.peak_frame) - rA.vh, cfg, P1.snr_db(1));
    for r = 1:nr
        case_rng(E, t, r, 0, 3); DA = D0A + sd_ch .* randn(size(D0A));
        case_rng(E, t, r, 0, 4); DB = D0B + sd_ch .* randn(size(D0B));
        GA = pick_cov(DA, rA, Gtrue, cfg); GB = pick_cov(DB, rB, Gtrue, cfg);
        for k = 1:nk
            case_rng(E, t, r, k, 5); UA = idx_uncertainty(DA, ops{k}, cfg, rA.seg, rA.fs, GA);
            case_rng(E, t, r, k, 6); UB = idx_uncertainty(DB, ops{k}, cfg, rB.seg, rB.fs, GB);
            if strcmp(cfg.uq.sd_source, 'mc'), sA = UA.sd_mc; sB = UB.sd_mc;
            else, sA = UA.sd_delta; sB = UB.sd_delta; end
            p = UA.point; g = TA(k, :); ok = ~isnan(p) & ~isnan(sA);
            PA(t, r, k, :) = p; PB(t, r, k, :) = UB.point; SA(t, r, k, :) = sA; SB(t, r, k, :) = sB;
            cen = {p, p, p - BF(k, :), p, p - BP(k, :), Ca(k, :) + Cc(k, :) .* p};
            hw  = {z * sA, z * sqrt(sA.^2 + RF(k, :).^2), z * sqrt(sA.^2 + SF(k, :).^2), ...
                   z * sqrt(sA.^2 + RP(k, :).^2), z * sqrt(sA.^2 + SP(k, :).^2), ...
                   z * sqrt((Cc(k, :) .* sA).^2 + Cs(k, :).^2)};
            for v = 1:nv
                h = double(abs(cen{v} - g) <= hw{v}); h(~ok) = NaN;
                H(t, r, k, :, v) = h; W(t, r, k, :, v) = hw{v};
            end
            d  = UB.point(qd) - UA.point(qd); dt = TB(k, qd) - TA(k, qd);
            s12 = sqrt(sA(qd).^2 + sB(qd).^2); okd = ~isnan(d) & ~isnan(s12);
            dcen = {d, d, d ./ Km(k, :)};
            dhw  = {z * s12, z * sqrt(s12.^2 + 2 * SP(k, qd).^2), ...
                    z * sqrt((s12 ./ Km(k, :)).^2 + (d .* Ks(k, :) ./ Km(k, :).^2).^2 + (Kr(k, :) ./ Km(k, :)).^2)};
            for v = 1:ndv
                h = double(abs(dcen{v} - dt) <= dhw{v}); h(~okd) = NaN;
                HD(t, r, k, :, v) = h; WD(t, r, k, :, v) = dhw{v};
            end
        end
    end
    fprintf('E10 prior test %d/%d  m=%+.3f rot=%+.1f deg  vd=%.2f left=%.2f  in_prior=%d\n', ...
        t, E.n_prior, pm(t), pt(t), cA.sim.vd_grad, cA.sim.left_factor, inP(t));
end

% ---- summaries with cluster-bootstrap CIs over test draws -----------------
rsB = RandStream('mt19937ar', 'Seed', E.boot_seed);
bidx = randi(rsB, E.n_prior, [E.n_prior, E.n_boot]); % same resamples for every cell
prow = {};
for k = 1:nk
    for i = 1:ni
        for v = 1:nv
            [c, lo, hi] = cluster_ci(H(:, :, k, i, v), bidx);
            prow{end+1} = struct('method', methods{k}, 'index', names{i}, 'interval', iv{v}, ...
                'coverage', c, 'ci_lo', lo, 'ci_hi', hi, ...
                'hw_mean', mean(reshape(W(:, :, k, i, v), [], 1), 'omitnan'), ...
                'n_draws', E.n_prior, 'n_rep', nr); %#ok<AGROW>
        end
    end
end
Tp = struct2table([prow{:}]);
writetable(Tp, fullfile(R.dir, 'E10_prior_coverage.csv'));
drow = {};
for k = 1:nk
    for i = 1:nd
        for v = 1:ndv
            [c, lo, hi] = cluster_ci(HD(:, :, k, i, v), bidx);
            drow{end+1} = struct('method', methods{k}, 'index', names{qd(i)}, 'interval', dv{v}, ...
                'coverage', c, 'ci_lo', lo, 'ci_hi', hi, ...
                'hw_mean', mean(reshape(WD(:, :, k, i, v), [], 1), 'omitnan'), ...
                'k_mean', Km(k, i), 'k_sd', Ks(k, i), 's_res', Kr(k, i)); %#ok<AGROW>
        end
    end
end
Td = struct2table([drow{:}]);
writetable(Td, fullfile(R.dir, 'E10_diff_coverage.csv'));
disp(Tp); disp(Td);

% ---- misspecified prior: coverage inside / outside the ensemble prior ------
if any(~inP) && any(inP)
    sub = {inP, ~inP}; sn = {'inside', 'outside'};
    prow = {}; drow = {};
    for gg = 1:2
        n_s = nnz(sub{gg}); bs = randi(rsB, n_s, [n_s, E.n_boot]);
        for k = 1:nk
            for i = 1:ni
                for v = 1:nv
                    [c, lo, hi] = cluster_ci(H(sub{gg}, :, k, i, v), bs);
                    prow{end+1} = struct('subset', sn{gg}, 'method', methods{k}, 'index', names{i}, ...
                        'interval', iv{v}, 'coverage', c, 'ci_lo', lo, 'ci_hi', hi, 'n_draws', n_s); %#ok<AGROW>
                end
            end
            for i = 1:nd
                for v = 1:ndv
                    [c, lo, hi] = cluster_ci(HD(sub{gg}, :, k, i, v), bs);
                    drow{end+1} = struct('subset', sn{gg}, 'method', methods{k}, 'index', names{qd(i)}, ...
                        'interval', dv{v}, 'coverage', c, 'ci_lo', lo, 'ci_hi', hi, 'n_draws', n_s); %#ok<AGROW>
                end
            end
        end
    end
    writetable(struct2table([prow{:}]), fullfile(R.dir, 'E10_prior_coverage_inout.csv'));
    writetable(struct2table([drow{:}]), fullfile(R.dir, 'E10_diff_coverage_inout.csv'));
end

out = struct('methods', {methods}, 'names', {names}, 'diff_names', {names(qd)}, ...
    'intervals', {iv}, 'diff_intervals', {dv}, 'em', em, 'et', et, 'pm', pm, 'pt', pt, ...
    'BF', BF, 'SF', SF, 'RF', RF, 'BP', BP, 'SP', SP, 'RP', RP, ...
    'Ca', Ca, 'Cc', Cc, 'Cs', Cs, 'Km', Km, 'Ks', Ks, 'Kr', Kr, 'psf', psf, ...
    'ErrF', ErrF, 'ErrP', ErrP, 'H', H, 'W', W, 'HD', HD, 'WD', WD, ...
    'PA', PA, 'PB', PB, 'SA', SA, 'SB', SB, 'TGA', TGA, 'TGB', TGB, ...
    'pat', pat, 'in_prior', inP, 'test_m_range', tm, 'test_rot_range', tr, ...
    'test_pattern', tp, 'test_contrast', tc, 'ens_from', ens_from);
save(fullfile(R.dir, 'E10_results.mat'), '-struct', 'out');

metrics.primary_name  = 'mean_cov_shiftP';
metrics.primary_value = mean(Tp.coverage(strcmp(Tp.interval, 'shiftP')), 'omitnan');
metrics.mean_cov_shiftF = mean(Tp.coverage(strcmp(Tp.interval, 'shiftF')), 'omitnan');
metrics.mean_cov_cal    = mean(Tp.coverage(strcmp(Tp.interval, 'cal')), 'omitnan');
metrics.mean_cov_ddiff  = mean(Td.coverage(strcmp(Td.interval, 'ddiff')), 'omitnan');
metrics.mean_cov_dnoise = mean(Td.coverage(strcmp(Td.interval, 'dnoise')), 'omitnan');
metrics.frac_test_in_prior = mean(inP);
end

function v = getopt(S, f, d)
if isfield(S, f) && ~isempty(S.(f)), v = S.(f); else, v = d; end
end

function ok = in_prior(m, rot, cA, cB, cfg, P1, E)
%true if geometry, pattern and second state of a test draw lie inside the ensemble prior
w  = @(x, r) x >= r(1) - 1e-12 && x <= r(2) + 1e-12;
P  = E.pattern; C = E.contrast;
ok = w(m, P1.ens_m_range) && w(rot, P1.ens_rot_range) && ...
     w(cA.sim.vd_grad, P.vd_grad) && w(cA.sim.left_factor, P.left_factor) && ...
     w(cA.sim.patch_sd, P.patch_sd) && w(cA.sim.eeli_grad, P.eeli_grad) && ...
     all(abs(cA.sim.anat.lung_c - cfg.sim.anat.lung_c) <= P.lung_c_jit + 1e-12) && ...
     all(abs(cA.sim.anat.lung_r ./ cfg.sim.anat.lung_r - 1) <= P.lung_r_jit + 1e-12) && ...
     w(cB.sim.vd_grad - cA.sim.vd_grad, C.d_vd_grad) && ...
     w(cB.sim.patch_sd / cA.sim.patch_sd, C.f_patch_sd);
end

% =========================================================================
function case_rng(E, t, r, k, part)
%deterministic global stream per test case (review 2026-11-27, M1): E10 and
%A3 draw the same recording jitter, channel noise and Monte Carlo samples
%for the same test case, so their common intervals give identical hits.
s = getopt(E, 'case_seed', []);
if isempty(s), return; end
rng(s + 100000 * t + 1000 * r + 10 * k + part, 'twister');
end

function [g, tg] = noisefree(st, ops, psf, c, tb)
g  = idx_vec(idx_from_states(st, ops, c));
tg = target(st.truth, psf, c, tb);
end

function tg = target(truth, psf, c, tb)
tg = idx_vec(truth.g);
gb = idx_vec(sim_truth_blur(truth, psf, c));
tg(tb) = gb(tb);
end

function cB = draw_contrast(c, rs, P)
%second state of the same subject: changed gradient and patchiness
cB = c;
cB.sim.vd_grad  = c.sim.vd_grad + P.d_vd_grad(1) + diff(P.d_vd_grad) * rand(rs);
cB.sim.patch_sd = c.sim.patch_sd * (P.f_patch_sd(1) + diff(P.f_patch_sd) * rand(rs));
end

function [c, lo, hi] = cluster_ci(Hdr, bidx)
%Hdr: draws x reps hits; resample draws (clusters) with replacement
pd = mean(Hdr, 2, 'omitnan');                 % per-draw coverage
c  = mean(pd, 'omitnan');
B  = size(bidx, 2); cb = nan(B, 1);
for b = 1:B, cb(b) = mean(pd(bidx(:, b)), 'omitnan'); end
lo = idx_quantile(cb, 0.025); hi = idx_quantile(cb, 0.975);
end

function Gn = pick_cov(D, rec, Gn_true, cfg)
switch cfg.uq.noise_cov
    case 'true',     Gn = Gn_true;
    case 'static',   Gn = idx_noise_cov(D, 'static', cfg.uq.shrink, double(rec.seg == 0));
    case '2nd_diff', Gn = idx_noise_cov(D, '2nd_diff', cfg.uq.shrink, rec.seg);
    otherwise, error('IdxUQ:noisecov', 'Unknown cfg.uq.noise_cov "%s".', cfg.uq.noise_cov);
end
end
