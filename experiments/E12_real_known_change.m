function [out, metrics] = E12_real_known_change(cfg, R)
%E12_REAL_KNOWN_CHANGE  Within-subject intervals on real data with a known change (study map C2).
%   E10 validates the within-subject interval in simulation only. E12 tests
%   it on the pig recordings where the true change is known:
%
%   A. Null change. A stable unit (one PEEP plateau of Dargaville, one whole
%      file of gh_pleural_cavity) is split into two sets of breaths whose
%      true index change is zero:
%        halves   first vs second half of the breaths (slow drift included)
%        oddeven  odd vs even breaths (drift cancels, tests the noise part)
%      The first cfg.e12.skip_frac of the breaths of a unit are dropped.
%      For Delta = g_B - g_A (index of the mean tidal image of each set):
%        noise   Delta +- z*s_n12              s_n12^2 = s_nA^2 + s_nB^2 (noise MC)
%        breath  Delta +- z*s_b12              s_b = per-breath SD / sqrt(n)
%        abs     Delta +- z*sqrt(s_n12^2 + 2*s_err^2)       (two absolute intervals)
%        diff    Delta/k +- z*sqrt((s_n12/k)^2 + (Delta*s_k/k^2)^2 + (s_res/k)^2)
%        diffb   as diff with s_b12 in place of s_n12
%      Coverage of 0 per unit; summary per dataset / split / index /
%      interval with a cluster bootstrap over recordings (files), and the SD
%      of the z scores Delta/s_n12 and Delta/s_b12 (1 = noise model right
%      size, > 1 = model too small).
%   B. Known direction (gh_pleural_cavity). Every volume of a series is
%      compared with the 0 ml file of the same series: sig_<interval> =
%      interval excludes 0, sign_ok = sign of Delta equals the HYPOTHESISED
%      direction cfg.e12.expect (RL: right pleural air / fluid compresses
%      the right lung, so RL is expected to fall; GI and CoV: no hypothesis,
%      NaN). Spearman rho of each index against volume per series.
%   Ensemble terms (b_mod, s_err, gain k_mean, k_sd, s_res) are computed as
%   in E7 on the pig mesh of each dataset with the E7 seed, so GI and CoV
%   reproduce the E7 values; RL gets its own contrast (left_factor).
%   if_peep_ali has no segment table (PEEP steps not stated) and gives no
%   units until data_registry lists its plateaus.
%   Outputs: E12_ensemble.csv, E12_null_pairs.csv, E12_null_summary.csv,
%   E12_dose_steps.csv, E12_dose_trend.csv, E12_results.mat.
%
%   Author: Hoang Nhut Huynh

E  = cfg.e12; reg = data_registry();
z  = idx_z(cfg.uq.level);
qn = {'GI', 'CoV', 'RL'}; nq = numel(qn);
iv = {'noise', 'breath', 'abs', 'diff', 'diffb'}; nv = numel(iv);
erows = {}; nrows = {}; srows = {}; trows = {}; keep = struct(); metrics = struct();

for d = 1:numel(E.datasets)
    dsn = E.datasets{d}; ent = reg.(dsn);
    [ops, cfgd] = idx_real_setup(ent, cfg, E.method);
    M = ens_terms(ent, ops, cfgd, cfg, E);
    fprintf('E12 %s: k GI %.2f+-%.2f CoV %.2f+-%.2f RL %.2f+-%.2f\n', dsn, ...
        M.km(1), M.ks(1), M.km(2), M.ks(2), M.km(3), M.ks(3));
    for i = 1:nq
        erows{end+1} = struct('dataset', dsn, 'index', qn{i}, 'b_mod', M.b(i), ...
            'sd_err', M.se(i), 'k_mean', M.km(i), 'k_sd', M.ks(i), 'sd_res', M.sr(i), ...
            'contrast', E.diff(i).field); %#ok<AGROW>
    end

    % ---- A. null change within stable units ---------------------------------
    U = null_units(ent); C = struct(); lastfile = '';
    for u = 1:numel(U)
        if exist(U(u).file, 'file') ~= 2
            warning('IdxUQ:nofile', 'E12: skipping missing file %s', U(u).file); continue
        end
        if ~strcmp(U(u).file, lastfile)
            C = load_rec(U(u).file, ent, ops, cfgd, cfg); lastfile = U(u).file;
        end
        ib = unit_breaths(C.T, U(u).frames);
        ib = ib(floor(E.skip_frac * numel(ib)) + 1:end);
        if numel(ib) < 2 * E.min_breaths, continue; end
        for sp = 1:numel(E.splits)
            [iA, iB] = split_breaths(ib, E.splits{sp});
            SA = set_stats(C, iA, ops, cfgd, cfg.uq.n_mc);
            SB = set_stats(C, iB, ops, cfgd, cfg.uq.n_mc);
            dl = SB.g - SA.g;
            [cen, hw, s12, b12] = change_intervals(dl, SA, SB, M, z);
            for i = 1:nq
                r = struct('dataset', dsn, 'file', U(u).fname, 'unit', U(u).label, ...
                    'split', E.splits{sp}, 'n_A', numel(iA), 'n_B', numel(iB), ...
                    'index', qn{i}, 'delta', dl(i), 'sd_n12', s12(i), 'sd_b12', b12(i), ...
                    'z_noise', dl(i) / s12(i), 'z_breath', dl(i) / b12(i));
                for v = 1:nv
                    r.(['cov_' iv{v}]) = double(abs(cen(i, v)) <= hw(i, v));
                    r.(['hw_' iv{v}])  = hw(i, v);
                end
                nrows{end+1} = r; %#ok<AGROW>
            end
        end
    end

    % ---- B. known direction: pleural volume steps -------------------------
    if isfield(ent, 'series')
        for s = 1:numel(ent.series)
            sr = ent.series(s); vols = sr.volumes(:)';
            f0 = find(vols == 0, 1); if isempty(f0), continue; end
            G = nan(numel(vols), nq); S = cell(1, numel(vols));
            for f = 1:numel(vols)
                if exist(sr.files{f}, 'file') ~= 2, continue; end
                Cf = load_rec(sr.files{f}, ent, ops, cfgd, cfg);
                ib = unit_breaths(Cf.T, []);
                ib = ib(floor(E.skip_frac * numel(ib)) + 1:end);
                S{f} = set_stats(Cf, ib, ops, cfgd, cfg.uq.n_mc); G(f, :) = S{f}.g;
            end
            if isempty(S{f0}), continue; end
            for f = find(vols ~= 0)
                if isempty(S{f}), continue; end
                dl = S{f}.g - S{f0}.g;
                [cen, hw] = change_intervals(dl, S{f0}, S{f}, M, z);
                for i = 1:nq
                    ex = E.expect.(qn{i});
                    r = struct('dataset', dsn, 'series', sr.name, 'volume', vols(f), ...
                        'index', qn{i}, 'g0', G(f0, i), 'g', G(f, i), 'delta', dl(i), ...
                        'delta_corr', dl(i) / M.km(i), 'expect_sign', ex, ...
                        'sign_ok', ifelse(isnan(ex), NaN, double(sign(dl(i)) == ex)));
                    for v = 1:nv
                        r.(['sig_' iv{v}]) = double(abs(cen(i, v)) > hw(i, v));
                        r.(['hw_' iv{v}])  = hw(i, v);
                    end
                    srows{end+1} = r; %#ok<AGROW>
                end
            end
            ok = ~isnan(G(:, 1));
            for i = 1:nq
                trows{end+1} = struct('dataset', dsn, 'series', sr.name, 'index', qn{i}, ...
                    'n_volumes', nnz(ok), 'rho_volume', idx_spearman(vols(ok), G(ok, i)'), ...
                    'expect_sign', E.expect.(qn{i})); %#ok<AGROW>
            end
        end
    end
    keep.(matlab.lang.makeValidName(dsn)) = M;
end

% ---- tables -----------------------------------------------------------------
writetable(struct2table([erows{:}]), fullfile(R.dir, 'E12_ensemble.csv'));
Tn = struct2table([nrows{:}]);
writetable(Tn, fullfile(R.dir, 'E12_null_pairs.csv'));
rsB = RandStream('mt19937ar', 'Seed', E.boot_seed);
sum_rows = {};
for d = 1:numel(E.datasets)
    for sp = 1:numel(E.splits)
        for i = 1:nq
            sel = strcmp(Tn.dataset, E.datasets{d}) & strcmp(Tn.split, E.splits{sp}) & ...
                  strcmp(Tn.index, qn{i});
            if ~any(sel), continue; end
            [~, ~, cl] = unique(Tn.file(sel));
            nf = max(cl); bidx = randi(rsB, nf, [nf, E.n_boot]);
            zn = Tn.z_noise(sel); zb = Tn.z_breath(sel);
            for v = 1:nv
                h = Tn.(['cov_' iv{v}])(sel);
                [c, lo, hi] = file_ci(h, cl, bidx);
                sum_rows{end+1} = struct('dataset', E.datasets{d}, 'split', E.splits{sp}, ...
                    'index', qn{i}, 'interval', iv{v}, 'coverage', c, 'ci_lo', lo, 'ci_hi', hi, ...
                    'n_units', nnz(sel), 'n_files', nf, ...
                    'hw_median', median(Tn.(['hw_' iv{v}])(sel), 'omitnan'), ...
                    'sd_z_noise', std(zn, 'omitnan'), 'sd_z_breath', std(zb, 'omitnan')); %#ok<AGROW>
            end
        end
    end
end
Ts = struct2table([sum_rows{:}]);
writetable(Ts, fullfile(R.dir, 'E12_null_summary.csv')); disp(Ts);
Td = table(); Tt = table();
if ~isempty(srows)
    Td = struct2table([srows{:}]); writetable(Td, fullfile(R.dir, 'E12_dose_steps.csv'));
    Tt = struct2table([trows{:}]); writetable(Tt, fullfile(R.dir, 'E12_dose_trend.csv'));
    disp(Td(:, {'series', 'volume', 'index', 'delta', 'sign_ok', 'sig_noise', 'sig_diff', 'sig_diffb'}));
    disp(Tt);
end
out = struct('keep', keep, 'null_pairs', Tn, 'null_summary', Ts, 'dose_steps', Td, 'dose_trend', Tt);
save(fullfile(R.dir, 'E12_results.mat'), '-struct', 'out');

% ---- metrics ----------------------------------------------------------------
for d = 1:numel(E.datasets)
    f = matlab.lang.makeValidName(E.datasets{d});
    for sp = 1:numel(E.splits)
        for v = 1:nv
            sel = strcmp(Ts.dataset, E.datasets{d}) & strcmp(Ts.split, E.splits{sp}) & ...
                  strcmp(Ts.interval, iv{v});
            metrics.(f).(sprintf('cov_%s_%s', E.splits{sp}, iv{v})) = Ts.coverage(sel)';
        end
    end
end
if ~isempty(Td)
    rl = strcmp(Td.index, 'RL');
    metrics.dose_RL_sign_ok = mean(Td.sign_ok(rl), 'omitnan');
    metrics.dose_RL_sig_diffb = mean(Td.sig_diffb(rl), 'omitnan');
end
sel = strcmp(Ts.split, 'halves') & strcmp(Ts.interval, 'noise');
metrics.primary_name  = 'mean_null_coverage_noise_halves';
metrics.primary_value = mean(Ts.coverage(sel), 'omitnan');
end

% =========================================================================
function M = ens_terms(ent, ops, cfgd, cfg, E)
%E7 ensemble on the pig mesh: absolute bias / SD and gain model per index
P1 = cfg.e1; nq = 3;
RS  = idx_resolution_maps(ops);
psf = mean(RS.res_elem, 'omitnan') / sqrt(2 * log(2));
fine = [ent.model '_lungs'];
rsE = RandStream('mt19937ar', 'Seed', E.ens_seed);
em = P1.ens_m_range(1)   + diff(P1.ens_m_range)   * rand(rsE, E.n_ens, 1);
et = P1.ens_rot_range(1) + diff(P1.ens_rot_range) * rand(rsE, E.n_ens, 1);
Err = nan(E.n_ens, nq);
Dh = cell(1, nq); Dt = Dh;
for i = 1:nq, Dh{i} = nan(E.n_ens, numel(E.diff(i).values)); Dt{i} = Dh{i}; end
for e = 1:E.n_ens
    fF = idx_order_electrodes(idx_make_fmdl(fine, ent, em(e)), ent);
    st = sim_states(fF, cfgd, et(e));
    g  = idx_from_states(st, ops, cfgd); gv = [g.GI, g.CoV, g.RL];
    t  = tgt(st.truth, psf, cfgd);
    Err(e, :) = gv - t;
    for i = 1:nq
        for c = 1:numel(E.diff(i).values)
            cB = cfgd; cB.sim.(E.diff(i).field) = E.diff(i).values(c);
            sB = sim_states(fF, cB, et(e));
            gB = idx_from_states(sB, ops, cB);
            hB = [gB.GI, gB.CoV, gB.RL]; tB = tgt(sB.truth, psf, cB);
            Dh{i}(e, c) = hB(i) - gv(i);
            Dt{i}(e, c) = tB(i) - t(i);
        end
    end
    if mod(e, 10) == 0, fprintf('E12 ensemble %d/%d\n', e, E.n_ens); end
end
M.b = mean(Err, 1, 'omitnan'); M.se = std(Err, 0, 1, 'omitnan');
M.km = nan(1, nq); M.ks = M.km; M.sr = M.km;
for i = 1:nq
    h = Dh{i}; t = Dt{i};
    k = sum(h .* t, 2, 'omitnan') ./ sum(t.^2, 2, 'omitnan');
    M.km(i) = mean(k, 'omitnan'); M.ks(i) = std(k, 'omitnan');
    M.sr(i) = std(reshape(h - k .* t, [], 1), 'omitnan');
end
M.Err = Err; M.Dh = Dh; M.Dt = Dt; M.em = em; M.et = et; M.psf = psf;
end

function t = tgt(truth, psf, c)
%targets as in E7: GI blurred truth, CoV and RL truth
gb = sim_truth_blur(truth, psf, c);
t = [gb.GI, truth.g.CoV, truth.g.RL];
end

function C = load_rec(file, ent, ops, cfgd, cfg)
V = idx_load_frames(file, ent, ops.M);
D = V - mean(V, 2);
C.D = D;
C.T = idx_breath_table(D, ops, cfgd, ent.fs);
C.L = idx_sqrtm(idx_noise_cov(D, '2nd_diff', cfg.uq.shrink));
end

function S = set_stats(C, ib, ops, cfgd, nmc)
%index of the mean tidal image of a set of breaths, noise-MC SD, per-breath SD
dI = C.D(:, C.T.ins(ib)); dE = C.D(:, C.T.exp(ib));
g  = idx_from_tv(ops.A * mean(dI - dE, 2), ops, cfgd);
S.g = [g.GI, g.CoV, g.RL];
Gs = nan(nmc, 3);
for s = 1:nmc
    gs = idx_from_tv(ops.A * mean((dI + C.L * randn(size(dI))) - ...
                                  (dE + C.L * randn(size(dE))), 2), ops, cfgd);
    Gs(s, :) = [gs.GI, gs.CoV, gs.RL];
end
S.sn = std(Gs, 0, 1, 'omitnan');
Q = idx_per_breath(dI, dE, ops, cfgd);
S.sb = std(Q(:, 1:3), 0, 1, 'omitnan') / sqrt(numel(ib));
S.n = numel(ib);
end

function [cen, hw, s12, b12] = change_intervals(dl, SA, SB, M, z)
%centres and half-widths (index x interval) of noise, breath, abs, diff, diffb
s12 = sqrt(SA.sn.^2 + SB.sn.^2); b12 = sqrt(SA.sb.^2 + SB.sb.^2);
dc  = dl ./ M.km;
cen = [dl(:), dl(:), dl(:), dc(:), dc(:)];
gw  = @(s) sqrt((s ./ M.km).^2 + (dl .* M.ks ./ M.km.^2).^2 + (M.sr ./ M.km).^2);
dw  = gw(s12); bw = gw(b12);
hw  = z * [s12(:), b12(:), reshape(sqrt(s12.^2 + 2 * M.se.^2), [], 1), dw(:), bw(:)];
end

function U = null_units(ent)
%stable units: PEEP plateaus (segments), else whole files (reference, series)
U = struct('file', {}, 'fname', {}, 'label', {}, 'frames', {});
if isfield(ent, 'segments')
    for f = 1:numel(ent.files)
        sg = ent.segments{f}; [~, nm] = fileparts(ent.files{f});
        for j = 1:size(sg, 1)
            U(end+1) = struct('file', ent.files{f}, 'fname', nm, 'label', ...
                sprintf('%s_seg%d_peep%g_limb%d', nm, j, sg(j, 3), sg(j, 4)), ...
                'frames', sg(j, 1:2)); %#ok<AGROW>
        end
    end
end
fl = {};
if isfield(ent, 'ref_file'), fl = {ent.ref_file}; end
if isfield(ent, 'series'), fl = [fl, ent.series.files]; end
fl = unique(fl, 'stable');
for f = 1:numel(fl)
    [~, nm] = fileparts(fl{f});
    U(end+1) = struct('file', fl{f}, 'fname', nm, 'label', nm, 'frames', []); %#ok<AGROW>
end
end

function ib = unit_breaths(T, frames)
if isempty(frames), ib = 1:T.n;
else, ib = find(T.ins >= frames(1) & T.ins <= frames(2));
end
ib = ib(:)';
end

function [iA, iB] = split_breaths(ib, how)
n = numel(ib);
switch how
    case 'halves',  h = floor(n / 2); iA = ib(1:h); iB = ib(n - h + 1:n);
    case 'oddeven', iA = ib(1:2:n); iB = ib(2:2:n);
    otherwise, error('IdxUQ:split', 'Unknown split "%s".', how);
end
end

function [c, lo, hi] = file_ci(h, cl, bidx)
%coverage over units, CI by resampling recordings (files) with replacement
c = mean(h, 'omitnan');
nf = max(cl); hs = nan(nf, 1); ns = zeros(nf, 1);
for f = 1:nf, v = h(cl == f); hs(f) = sum(v, 'omitnan'); ns(f) = nnz(~isnan(v)); end
B = size(bidx, 2); cb = nan(B, 1);
for b = 1:B, j = bidx(:, b); cb(b) = sum(hs(j)) / max(1, sum(ns(j))); end
lo = idx_quantile(cb, 0.025); hi = idx_quantile(cb, 0.975);
end

function v = ifelse(c, a, b)
if c, v = a; else, v = b; end
end
