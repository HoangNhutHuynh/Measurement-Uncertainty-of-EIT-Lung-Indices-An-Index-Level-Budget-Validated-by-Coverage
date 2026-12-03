function [out, metrics] = A3_baselines(cfg, R)
%A3_BASELINES  External uncertainty baselines on the E10 test draws (panel review, risk 2).
%   Same test draws as E10: geometry from cfg.e10.prior_seed, ventilation
%   pattern from cfg.e10.prior_pat_seed (the second-state draws are made
%   and discarded so that the pattern stream stays aligned), optional
%   test_m_range / test_rot_range / test_pattern as in E10 for the
%   misspecified-prior scenario. Only state A is simulated. With
%   cfg.e10.case_seed set (review 2026-11-27, M1), recording jitter, noise
%   and Monte Carlo samples of every test case are those of E10 run with
%   the same case_seed, so shiftP / modP / cal reproduce the E10 hits and
%   all intervals are scored on the same realizations; the cluster
%   bootstrap then uses cfg.a3.n_boot / boot_seed = cfg.e10 values.
%
%   Intervals (alpha = 1 - cfg.uq.level):
%     noise      p +- z s_n
%     shiftP     (p - b_P) +- z sqrt(s_n^2 + s_err,P^2)      (paper, pattern prior)
%     modP       p +- z sqrt(s_n^2 + s_rms,P^2)              (paper)
%     cal        a + c p +- z sqrt(c^2 s_n^2 + s_cal^2)      (paper, value-dependent)
%     aea_shift  approximation error approach, linear: model error at the
%                voltage level eps = dv(actual geometry) - dv(nominal
%                geometry, same pattern) over the calibration draws, mapped
%                to the index by the first-order index gradient at the test
%                estimate, delta_g = W' eps (GI, CoV, RL: W = A' G as in
%                idx_uncertainty 'delta'; dEELI: first order of N/T).
%                (p - mean(delta_g)) +- z sqrt(s_n^2 + var(delta_g))
%     aea_mod    p +- z sqrt(s_n^2 + mean(delta_g)^2 + var(delta_g))
%     quant      empirical quantiles of the calibration residuals r = p_e - g*_e
%                (noisy calibration recordings): [p - q_{1-a/2}, p - q_{a/2}]
%     conf       split conformal: calibration split in two halves; bias
%                b = mean(r) on half 1, score |r - b| on half 2,
%                q = ceil((n2+1)(1-alpha))-th smallest score; (p - b) +- q
%   The calibration draws (cfg.a3.n_cal, seed cfg.a3.cal_seed) come from
%   the ensemble prior (cfg.e1 geometry, cfg.e10.pattern); each is
%   simulated as a noisy recording like a test case (for quant and conf)
%   and as noise-free states at the actual and nominal geometry (for AEA).
%   Ensemble terms of the paper intervals are loaded from cfg.a3.ens_from
%   (E10_results.mat); if empty (smoke run) they are estimated from the
%   noise-free calibration states.
%   Scores: coverage with a cluster-bootstrap CI over test draws, mean
%   half-width and mean interval (Winkler) score
%   IS = (u - l) + (2/alpha)(l - y)[y < l] + (2/alpha)(y - u)[y > u].
%   Outputs: A3_coverage.csv, A3_summary.csv, A3_calibration.csv, A3_results.mat.
%
%   Author: Hoang Nhut Huynh

A = cfg.a3; E = cfg.e10; P1 = cfg.e1;
z = idx_z(cfg.uq.level); alpha = 1 - cfg.uq.level;
names = idx_names(); ni = numel(names);
tb = logical(P1.mod_target_blur(:)');
tm = getopt(E, 'test_m_range', P1.ens_m_range);
tr = getopt(E, 'test_rot_range', P1.ens_rot_range);
tp = getopt(E, 'test_pattern', E.pattern);
tc = getopt(E, 'test_contrast', E.contrast);
nr = getopt(A, 'n_prior_rep', E.n_prior_rep);

methods = E.methods; nk = numel(methods);
fmdl_inv = idx_make_fmdl(cfg.model.inv, cfg.model, 0);
ops = cell(nk, 1); psf = nan(nk, 1);
for k = 1:nk
    ops{k} = idx_make_ops(methods{k}, fmdl_inv, cfg);
    RS = idx_resolution_maps(ops{k});
    psf(k) = mean(RS.res_elem, 'omitnan') / sqrt(2 * log(2));
end
f0 = idx_make_fmdl(cfg.model.fine, cfg.model, 0);          % nominal geometry (data mesh)

% ---- calibration draws: noisy recordings + noise-free states ---------------
nc = A.n_cal;
rsC = RandStream('mt19937ar', 'Seed', A.cal_seed);
cm = P1.ens_m_range(1)   + diff(P1.ens_m_range)   * rand(rsC, nc, 1);
ct = P1.ens_rot_range(1) + diff(P1.ens_rot_range) * rand(rsC, nc, 1);
Rc   = nan(nc, nk, ni);            % noisy residual p - g*
Ec   = nan(nc, nk, ni);            % noise-free error (for smoke-run ensemble terms)
Gc   = nan(nc, nk, ni); Tc = Gc;   % noise-free estimate and target (value-dependent fit)
epsT = []; epsN = [];              % voltage-level model error (M x nc)
for e = 1:nc
    c  = idx_draw_pattern(cfg, rsC, E.pattern);
    fe = idx_make_fmdl(cfg.model.fine, cfg.model, cm(e));
    st  = sim_states(fe, c, ct(e));
    st0 = sim_states(f0, c, 0);
    dT = (st.v_ins - st.v_exp) - (st0.v_ins - st0.v_exp);
    dN = (st.v_expB - st.v_exp) - (st0.v_expB - st0.v_exp);
    if isempty(epsT), epsT = nan(numel(dT), nc); epsN = epsT; end
    epsT(:, e) = dT; epsN(:, e) = dN;
    rc = sim_recording(fe, c, ct(e));
    sd_ch = sim_noise_model(rc.V(:, rc.peak_frame) - rc.vh, cfg, P1.snr_db(1));
    Dc = rc.V - rc.vh + sd_ch .* randn(size(rc.V));
    for k = 1:nk
        tg = target(rc.truth, psf(k), c, tb);
        p  = idx_vec(idx_from_frames(Dc, ops{k}, cfg, rc.seg, rc.fs));
        Rc(e, k, :) = p - tg;
        g0 = idx_vec(idx_from_states(st, ops{k}, c));
        gr = idx_from_frames(rc.V - rc.vh, ops{k}, cfg, rc.seg, rc.fs);
        g0(strcmp(names, 'dEELI_rel')) = gr.dEELI_rel;   % matched estimator (P0-02)
        t0 = target(st.truth, psf(k), c, tb);
        Ec(e, k, :) = g0 - t0; Gc(e, k, :) = g0; Tc(e, k, :) = t0;
    end
    if mod(e, 10) == 0, fprintf('A3 calibration %d/%d\n', e, nc); end
end
epsTc = epsT - mean(epsT, 2, 'omitnan');
epsNc = epsN - mean(epsN, 2, 'omitnan');
mT = mean(epsT, 2, 'omitnan'); mN = mean(epsN, 2, 'omitnan');

% ---- paper terms (pattern-prior ensemble) -----------------------------------
ens_from = getopt(A, 'ens_from', '');
if ~isempty(ens_from)
    S = load(fullfile(ens_from, 'E10_results.mat'), 'methods', 'names', 'BP', 'SP', 'RP', 'Ca', 'Cc', 'Cs');
    if ~isequal(S.methods, methods) || ~isequal(S.names, names)
        error('IdxUQ:a3', 'A3: methods / indices of %s differ from cfg.e10.', ens_from);
    end
    BP = S.BP; SP = S.SP; RP = S.RP; Ca = S.Ca; Cc = S.Cc; Cs = S.Cs;
else
    st2 = @(X, f) reshape(f(X), nk, ni);
    BP = st2(Ec, @(X) mean(X, 1, 'omitnan')); SP = st2(Ec, @(X) std(X, 0, 1, 'omitnan'));
    RP = st2(Ec, @(X) sqrt(mean(X.^2, 1, 'omitnan')));
    Ca = nan(nk, ni); Cc = Ca; Cs = Ca;
    for k = 1:nk
        for i = 1:ni
            x = Gc(:, k, i); y = Tc(:, k, i); v = ~isnan(x) & ~isnan(y);
            b = [ones(nnz(v), 1), x(v)] \ y(v); Ca(k, i) = b(1); Cc(k, i) = b(2);
            Cs(k, i) = std(y(v) - [ones(nnz(v), 1), x(v)] * b);
        end
    end
    fprintf('A3: no ens_from, paper terms estimated from the %d calibration states\n', nc);
end

% ---- quantile and split-conformal terms from the noisy calibration residuals ----
h1 = 1:floor(nc / 2); h2 = floor(nc / 2) + 1:nc;
Qlo = nan(nk, ni); Qhi = Qlo; Cb = Qlo; Cq = Qlo;
crow = {};
for k = 1:nk
    for i = 1:ni
        r = Rc(:, k, i); ok = ~isnan(r);
        Qlo(k, i) = idx_quantile(r(ok), alpha / 2);
        Qhi(k, i) = idx_quantile(r(ok), 1 - alpha / 2);
        r1 = r(h1); r1 = r1(~isnan(r1)); r2 = r(h2); r2 = r2(~isnan(r2));
        Cb(k, i) = mean(r1);
        s = sort(abs(r2 - Cb(k, i))); n2 = numel(s); kq = ceil((n2 + 1) * (1 - alpha));
        if kq <= n2, Cq(k, i) = s(kq); else, Cq(k, i) = Inf; end
        crow{end+1} = struct('method', methods{k}, 'index', names{i}, 'n_cal', nnz(ok), ...
            'resid_mean', mean(r(ok)), 'resid_sd', std(r(ok)), 'q_lo', Qlo(k, i), 'q_hi', Qhi(k, i), ...
            'conf_bias', Cb(k, i), 'conf_q', Cq(k, i), ...
            'b_P', BP(k, i), 's_err_P', SP(k, i)); %#ok<AGROW>
    end
end
writetable(struct2table([crow{:}]), fullfile(R.dir, 'A3_calibration.csv'));

% ---- test draws (as in E10) ----------------------------------------------------
rsT = RandStream('mt19937ar', 'Seed', E.prior_seed);
pm = tm(1) + diff(tm) * rand(rsT, E.n_prior, 1);
pt = tr(1) + diff(tr) * rand(rsT, E.n_prior, 1);
rsQ = RandStream('mt19937ar', 'Seed', E.prior_pat_seed);
iv = {'noise', 'shiftP', 'modP', 'cal', 'aea_shift', 'aea_mod', 'quant', 'conf'}; nv = numel(iv);
LO = nan(E.n_prior, nr, nk, ni, nv); HI = LO;
Pt = nan(E.n_prior, nr, nk, ni); St = Pt; Tt = nan(E.n_prior, nk, ni);
Ba = Pt; Sa = Pt;                                        % AEA bias and SD per case
for t = 1:E.n_prior
    fd = idx_make_fmdl(cfg.model.fine, cfg.model, pm(t));
    cA = idx_draw_pattern(cfg, rsQ, tp);
    draw_contrast(cA, rsQ, tc);                          % keep the pattern stream aligned with E10
    case_rng(E, t, 0, 0, 1); rA = sim_recording(fd, cA, pt(t));
    D0A = rA.V - rA.vh;
    for k = 1:nk, Tt(t, k, :) = target(rA.truth, psf(k), cA, tb); end
    [sd_ch, Gtrue] = sim_noise_model(rA.V(:, rA.peak_frame) - rA.vh, cfg, P1.snr_db(1));
    for r = 1:nr
        case_rng(E, t, r, 0, 3); DA = D0A + sd_ch .* randn(size(D0A));
        GA = pick_cov(DA, rA, Gtrue, cfg);
        for k = 1:nk
            case_rng(E, t, r, k, 5); U = idx_uncertainty(DA, ops{k}, cfg, rA.seg, rA.fs, GA);
            if strcmp(cfg.uq.sd_source, 'mc'), s = U.sd_mc; else, s = U.sd_delta; end
            p = U.point; Pt(t, r, k, :) = p; St(t, r, k, :) = s;
            [ba, sa] = aea_terms(U, ops{k}, mT, mN, epsTc, epsNc);
            Ba(t, r, k, :) = ba; Sa(t, r, k, :) = sa;
            cen = {p, p - BP(k, :), p, Ca(k, :) + Cc(k, :) .* p, p - ba, p, ...
                   p - (Qhi(k, :) + Qlo(k, :)) / 2, p - Cb(k, :)};
            hw  = {z * s, z * sqrt(s.^2 + SP(k, :).^2), z * sqrt(s.^2 + RP(k, :).^2), ...
                   z * sqrt((Cc(k, :) .* s).^2 + Cs(k, :).^2), z * sqrt(s.^2 + sa.^2), ...
                   z * sqrt(s.^2 + ba.^2 + sa.^2), (Qhi(k, :) - Qlo(k, :)) / 2, Cq(k, :)};
            for v = 1:nv
                LO(t, r, k, :, v) = cen{v} - hw{v}; HI(t, r, k, :, v) = cen{v} + hw{v};
            end
        end
    end
    fprintf('A3 test %d/%d  m=%+.3f rot=%+.1f deg\n', t, E.n_prior, pm(t), pt(t));
end

% ---- scores ----------------------------------------------------------------
Y  = repmat(reshape(Tt, E.n_prior, 1, nk, ni), [1, nr, 1, 1]);
rsB = RandStream('mt19937ar', 'Seed', A.boot_seed);
bidx = randi(rsB, E.n_prior, [E.n_prior, A.n_boot]);
rows = {}; Hit = nan(size(LO));
for v = 1:nv
    lo = LO(:, :, :, :, v); hi = HI(:, :, :, :, v);
    h = double(Y >= lo & Y <= hi); h(isnan(lo) | isnan(Y)) = NaN;
    Hit(:, :, :, :, v) = h;
    is = (hi - lo) + (2 / alpha) * max(lo - Y, 0) + (2 / alpha) * max(Y - hi, 0);
    for k = 1:nk
        for i = 1:ni
            [c, cl, ch] = cluster_ci(h(:, :, k, i), bidx);
            w = (hi(:, :, k, i) - lo(:, :, k, i)) / 2; sc = is(:, :, k, i);
            rows{end+1} = struct('method', methods{k}, 'index', names{i}, 'interval', iv{v}, ...
                'coverage', c, 'ci_lo', cl, 'ci_hi', ch, ...
                'hw_mean', mean(w(:), 'omitnan'), 'winkler_mean', mean(sc(:), 'omitnan'), ...
                'n_draws', E.n_prior, 'n_rep', nr); %#ok<AGROW>
        end
    end
end
Tc_ = struct2table([rows{:}]);
writetable(Tc_, fullfile(R.dir, 'A3_coverage.csv'));
srow = {};
for i = 1:ni
    for v = 1:nv
        sel = strcmp(Tc_.index, names{i}) & strcmp(Tc_.interval, iv{v});
        srow{end+1} = struct('index', names{i}, 'interval', iv{v}, ...
            'cov_min', min(Tc_.coverage(sel)), 'cov_max', max(Tc_.coverage(sel)), ...
            'n_not_below', nnz(Tc_.ci_hi(sel) >= 0.95 - 1e-9), 'n_methods', nnz(sel), ...
            'hw_min', min(Tc_.hw_mean(sel)), 'hw_max', max(Tc_.hw_mean(sel)), ...
            'winkler_median', median(Tc_.winkler_mean(sel), 'omitnan')); %#ok<AGROW>
    end
end
Ts = struct2table([srow{:}]);
writetable(Ts, fullfile(R.dir, 'A3_summary.csv'));
disp(Ts);

out = struct('methods', {methods}, 'names', {names}, 'intervals', {iv}, 'pm', pm, 'pt', pt, ...
    'cm', cm, 'ct', ct, 'Rc', Rc, 'Ec', Ec, 'P', Pt, 'S', St, 'T', Tt, 'LO', LO, 'HI', HI, ...
    'Hit', Hit, 'AEA_b', Ba, 'AEA_s', Sa, 'BP', BP, 'SP', SP, 'RP', RP, ...
    'Ca', Ca, 'Cc', Cc, 'Cs', Cs, 'Qlo', Qlo, 'Qhi', Qhi, 'Cb', Cb, 'Cq', Cq, ...
    'test_m_range', tm, 'test_rot_range', tr, 'ens_from', ens_from);
save(fullfile(R.dir, 'A3_results.mat'), '-struct', 'out');

sel = strcmp(Tc_.index, 'CoV');
for v = 1:nv
    metrics.(['cov_CoV_' iv{v}]) = mean(Tc_.coverage(sel & strcmp(Tc_.interval, iv{v})), 'omitnan');
end
metrics.primary_name  = 'mean_cov_CoV_conf';
metrics.primary_value = metrics.cov_CoV_conf;
end

% =========================================================================
function [ba, sa] = aea_terms(U, ops, mT, mN, epsTc, epsNc)
%linear AEA: first-order index change for the voltage-level model error
ba = nan(1, 4); sa = ba;
aux = U.aux;
if isempty(aux.tv) || isnan(U.point(1)), return; end
tv = aux.tv; roi = aux.roi; t = tv(roi); S = sum(t); g = U.point;
G = zeros(numel(tv), 3);
G(roi, 1) = (sign(t - median(t)) - g(1)) / S;
G(roi, 2) = (100 * ops.v(roi) - g(2)) / S;
G(roi, 3) = (double(ops.u(roi) < 0.5) - g(3)) / S;
W = ops.A' * G;                                          % M x 3
ba(1:3) = (W' * mT)';
sa(1:3) = std(W' * epsTc, 0, 2)';
T = sum(tv);                                             % TVglob
if ~isnan(g(4)) && T ~= 0
    a = sum(ops.A, 1)';                                  % global sum of the image
    N = g(4) * T;
    lin = @(eN, eT) (a' * eN) / T - N * (a' * eT) / T^2;
    ba(4) = lin(mN, mT);
    sa(4) = std(lin(epsNc, epsTc));
end
end

function tg = target(truth, psf, c, tb)
tg = idx_vec(truth.g);
gb = idx_vec(sim_truth_blur(truth, psf, c));
tg(tb) = gb(tb);
end

function cB = draw_contrast(c, rs, P)
cB = c;
cB.sim.vd_grad  = c.sim.vd_grad + P.d_vd_grad(1) + diff(P.d_vd_grad) * rand(rs);
cB.sim.patch_sd = c.sim.patch_sd * (P.f_patch_sd(1) + diff(P.f_patch_sd) * rand(rs));
end

function [c, lo, hi] = cluster_ci(Hdr, bidx)
pd = mean(Hdr, 2, 'omitnan');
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

function case_rng(E, t, r, k, part)
%deterministic global stream per test case (review 2026-11-27, M1): E10 and
%A3 draw the same recording jitter, channel noise and Monte Carlo samples
%for the same test case, so their common intervals give identical hits.
s = getopt(E, 'case_seed', []);
if isempty(s), return; end
rng(s + 100000 * t + 1000 * r + 10 * k + part, 'twister');
end

function v = getopt(S, f, d)
if isfield(S, f) && ~isempty(S.(f)), v = S.(f); else, v = d; end
end
