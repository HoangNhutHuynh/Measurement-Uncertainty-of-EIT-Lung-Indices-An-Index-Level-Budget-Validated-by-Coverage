function [out, metrics] = A4_nmc_check(cfg, R)
%A4_NMC_CHECK  Convergence of the Monte Carlo noise SD s_n in the number of samples (review 2026-11-27, M3).
%   Test geometries and ventilation patterns from the ensemble prior
%   (cfg.e1 geometry, cfg.e10.pattern), own seeds. For every noisy test
%   recording and reconstructor, s_n is computed with each n_mc in
%   cfg.a4.n_mc_list from independent Monte Carlo streams; the largest
%   n_mc is the reference. Reported per reconstructor and index:
%     ratio s_n(n_mc) / s_n(ref): median, 5th and 95th percentiles
%     noise-interval coverage of the noise-free value g_bar (as in the
%     E1 "noise interval against the noise-free value" check), with
%     z * s_n(n_mc), and for n_mc = 60 also with t_{59} = 2.0010
%   Outputs: A4_nmc_cases.csv (long), A4_nmc_summary.csv, A4_results.mat.
%
%   Author: Hoang Nhut Huynh

A = cfg.a4; E = cfg.e10; P1 = cfg.e1;
z = idx_z(cfg.uq.level); t59 = 2.0010;               % t quantile, 0.975, 59 dof (no toolbox)
names = idx_names(); ni = numel(names);
nlist = A.n_mc_list(:)'; nm = numel(nlist);
nd = A.n_draws; nr = A.n_rep;

methods = A.methods; nk = numel(methods);
fmdl_inv = idx_make_fmdl(cfg.model.inv, cfg.model, 0);
ops = cell(nk, 1);
for k = 1:nk, ops{k} = idx_make_ops(methods{k}, fmdl_inv, cfg); end

cm = cfg; cm.uq.method = 'mc';                        % MC only, no delta method needed
c0 = cm;  c0.uq.n_mc = 2;                             % noise-free point only

rsT = RandStream('mt19937ar', 'Seed', A.seed);
pm = P1.ens_m_range(1) + diff(P1.ens_m_range) * rand(rsT, nd, 1);
pt = P1.ens_rot_range(1) + diff(P1.ens_rot_range) * rand(rsT, nd, 1);
rsQ = RandStream('mt19937ar', 'Seed', A.seed + 1);

S  = nan(nd, nr, nk, ni, nm);                         % s_n per n_mc
Pn = nan(nd, nr, nk, ni);                             % noisy point estimate
G0 = nan(nd, nk, ni);                                 % noise-free value g_bar
tic;
for t = 1:nd
    fd = idx_make_fmdl(cfg.model.fine, cfg.model, pm(t));
    cA = idx_draw_pattern(cfg, rsQ, E.pattern);
    rng(A.seed + 100000 * t, 'twister');
    rA = sim_recording(fd, cA, pt(t));
    D0 = rA.V - rA.vh;
    [sd_ch, Gtrue] = sim_noise_model(rA.V(:, rA.peak_frame) - rA.vh, cfg, P1.snr_db(1));
    for k = 1:nk
        U0 = idx_uncertainty(D0, ops{k}, c0, rA.seg, rA.fs, Gtrue);
        G0(t, k, :) = U0.point;
    end
    for r = 1:nr
        rng(A.seed + 100000 * t + 1000 * r, 'twister');
        D  = D0 + sd_ch .* randn(size(D0));
        Gn = pick_cov(D, rA, Gtrue, cfg);
        for k = 1:nk
            for m = 1:nm
                rng(A.seed + 100000 * t + 1000 * r + 10 * k + m, 'twister');  % independent MC streams
                cm.uq.n_mc = nlist(m);
                U = idx_uncertainty(D, ops{k}, cm, rA.seg, rA.fs, Gn);
                S(t, r, k, :, m) = U.sd_mc;
                if m == 1, Pn(t, r, k, :) = U.point; end
            end
        end
    end
    fprintf('A4 draw %d/%d  m=%+.3f rot=%+.1f deg  (%.0f s)\n', t, nd, pm(t), pt(t), toc);
end

% ---- summaries -------------------------------------------------------------------
ref = S(:, :, :, :, nm);
rows = {}; crow = {};
for k = 1:nk
    for i = 1:ni
        sr = ref(:, :, k, i); g0 = repmat(G0(:, k, i), 1, nr); p = Pn(:, :, k, i);
        for m = 1:nm
            sm = S(:, :, k, i, m); q = sm(:) ./ sr(:); q = q(isfinite(q));
            h = abs(p - g0) <= z * sm; h = double(h); h(isnan(p) | isnan(sm)) = NaN;
            row = struct('method', methods{k}, 'index', names{i}, 'n_mc', nlist(m), ...
                'ratio_median', idx_quantile(q, 0.5), 'ratio_p05', idx_quantile(q, 0.05), ...
                'ratio_p95', idx_quantile(q, 0.95), 'ratio_cv', std(q) / mean(q), ...
                'cov_noise_z', mean(h(:), 'omitnan'), 'cov_noise_t59', NaN, 'n_cases', numel(q));
            if nlist(m) == 60
                ht = double(abs(p - g0) <= t59 * sm); ht(isnan(p) | isnan(sm)) = NaN;
                row.cov_noise_t59 = mean(ht(:), 'omitnan');
            end
            rows{end+1} = row; %#ok<AGROW>
            for c = find(isfinite(sm(:)))'
                [td, tr_] = ind2sub(size(sm), c);
                crow{end+1} = struct('draw', td, 'rep', tr_, 'method', methods{k}, 'index', names{i}, ...
                    'n_mc', nlist(m), 's_n', sm(c), 's_ref', sr(c), 'point', p(c), 'g_bar', g0(c)); %#ok<AGROW>
            end
        end
    end
end
Ts = struct2table([rows{:}]);
writetable(Ts, fullfile(R.dir, 'A4_nmc_summary.csv'));
writetable(struct2table([crow{:}]), fullfile(R.dir, 'A4_nmc_cases.csv'));
disp(Ts(Ts.n_mc == nlist(1), :));

out = struct('methods', {methods}, 'names', {names}, 'n_mc_list', nlist, 'pm', pm, 'pt', pt, ...
    'S', S, 'P', Pn, 'G0', G0);
save(fullfile(R.dir, 'A4_results.mat'), '-struct', 'out');

sel = Ts.n_mc == nlist(1);
metrics.ratio_cv_nmc1   = median(Ts.ratio_cv(sel), 'omitnan');
metrics.cov_noise_nmc1  = mean(Ts.cov_noise_z(sel), 'omitnan');
metrics.cov_noise_ref   = mean(Ts.cov_noise_z(Ts.n_mc == nlist(end)), 'omitnan');
metrics.primary_name    = 'median_ratio_cv_at_first_n_mc';
metrics.primary_value   = metrics.ratio_cv_nmc1;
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
