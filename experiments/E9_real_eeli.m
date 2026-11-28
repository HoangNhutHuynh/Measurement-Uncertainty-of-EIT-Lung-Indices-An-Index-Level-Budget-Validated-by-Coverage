function [out, metrics] = E9_real_eeli(cfg, R)
%E9_REAL_EELI  Model-error interval for EELI_rel on the real PEEP trials.
%   E7 does not shift EELI_rel: its model bias is non-linear in the EELI
%   amplitude (E1 small_amp), and on the pig data EELI_rel reaches ~25
%   tidal units, far beyond the simulated 0.5. E9 gives an
%   amplitude-matched correction instead.
%
%   EELI_rel = (EELI_seg - EELI_seg1) / TVglob_seg1, exactly as in E5
%   (same reconstructor, reference frames, breath table, segments). Both
%   numerator and denominator are global sums of the linear image
%   sum(A*dV), so the ratio carries the error of two global gains:
%     g_N(c) = sum(A*(v(c)    - v0)) / true sum,  EELI-type change, amplitude c
%     g_T(t) = sum(A*(v_t(t)  - v0)) / true sum,  tidal-type change, amplitude t
%   (c, t = relative drop of lung conductivity; spatial patterns an.ue and
%   an.w of sim_anatomy). true EELI_rel = observed EELI_rel * g_T / g_N.
%
%   1. Ensemble on the PIG mesh (data on '<model>_lungs'), shape distortion
%      m and belt rotation from the E1 prior, as E7. Per draw and amplitude:
%      g_N, g_T and the relative data change rho = ||v - v0|| / ||v0||.
%   2. Amplitude matching on the real data: rho_N of a segment =
%      ||mean dE_seg - mean dE_seg1|| / ||V_ref||, rho_T = tidal change of
%      segment 1 / ||V_ref||. In each draw rho -> amplitude through that
%      draw's rho(c) curve, then the factor F = g_T(t*) / g_N(c*).
%      rho above the simulated range is clamped and flagged (extrap).
%   3. Intervals:
%        raw    block bootstrap of breaths within segments (as E5)
%        corr   bootstrap replicate x factor of ONE random draw per replicate
%               (the geometry error is common to all segments of a
%               recording, so one draw applies to the whole recording)
%      Hysteresis (mean falling - rising limb at common PEEP) and Spearman
%      rho per limb are recomputed on every corrected replicate.
%      frac_draws_same_rho = share of ensemble draws (point data) whose
%      corrected sequence has the same Spearman rho as the raw one.
%      Sensitivity of the amplitude matching: corr_point with rho_real
%      scaled by 0.5 and by 2 (corr_point_rho05 / corr_point_rho2).
%   Outputs: E9_ensemble.csv (gain curves), E9_real_eeli.csv (segments),
%   E9_summary.csv (hysteresis, rho per file), E9_results.mat.
%   Caveat: synthetic anatomy and synthetic EELI pattern (dorsally weighted
%   an.ue) on the pig contour, not the animal's own anatomy.
%
%   Author: Hoang Nhut Huynh

E5 = cfg.e5; E = cfg.e9; P1 = cfg.e1; S = cfg.sim;
reg = data_registry(); ent = reg.(E5.dataset);
[ops, cfgd] = idx_real_setup(ent, cfg, E5.method);
aT = sum(ops.A, 1);
a  = (1 - cfg.uq.level) / 2;
cN = E.amp_eeli(:)'; cT = E.amp_tidal(:)'; nN = numel(cN); nT = numel(cT);

% ---- 1. ensemble on the pig mesh ----------------------------------------
fine = [ent.model '_lungs'];
rsE  = RandStream('mt19937ar', 'Seed', E.ens_seed);
em = P1.ens_m_range(1)   + diff(P1.ens_m_range)   * rand(rsE, E.n_ens, 1);
et = P1.ens_rot_range(1) + diff(P1.ens_rot_range) * rand(rsE, E.n_ens, 1);
gN = nan(E.n_ens, nN); rN = gN; gT = nan(E.n_ens, nT); rT = gT;
for e = 1:E.n_ens
    fF = idx_order_electrodes(idx_make_fmdl(fine, ent, em(e)), ent);
    [an, sig0] = sim_element_anatomy(fF, cfgd, et(e));
    img = mk_image(fF, sig0);
    v0  = fwd_solve(img); v0 = v0.meas;
    at  = sim_truth(fF, cfgd, 1); at = at.anat;          % truth at theta = 0
    n0  = S.sigma_lung * sum(at.ue .* at.lung);
    t0  = S.sigma_lung * sum(at.w  .* at.lung);
    for j = 1:nN
        img.elem_data = sig0 - cN(j) * S.sigma_lung * (an.ue .* an.lung);
        v = fwd_solve(img); dv = v.meas - v0;
        gN(e, j) = sum(ops.A * dv) / (cN(j) * n0);
        rN(e, j) = norm(dv) / norm(v0);
    end
    for j = 1:nT
        img.elem_data = sig0 - cT(j) * S.sigma_lung * (an.w .* an.lung);
        v = fwd_solve(img); dv = v.meas - v0;
        gT(e, j) = sum(ops.A * dv) / (cT(j) * t0);
        rT(e, j) = norm(dv) / norm(v0);
    end
    if mod(e, 10) == 0, fprintf('E9 ensemble %d/%d\n', e, E.n_ens); end
end
[~, iref] = min(abs(cT - S.tidal));
erows = {};
for j = 1:nN
    q = gN(:, j) ./ gT(:, iref);
    erows{end+1} = struct('type', 'eeli', 'amp', cN(j), 'rho_mean', mean(rN(:, j)), ...
        'rho_sd', std(rN(:, j)), 'gain_mean', mean(gN(:, j)), 'gain_sd', std(gN(:, j)), ...
        'ratio_to_tidal_ref_mean', mean(q), 'ratio_to_tidal_ref_sd', std(q)); %#ok<AGROW>
end
for j = 1:nT
    erows{end+1} = struct('type', 'tidal', 'amp', cT(j), 'rho_mean', mean(rT(:, j)), ...
        'rho_sd', std(rT(:, j)), 'gain_mean', mean(gT(:, j)), 'gain_sd', std(gT(:, j)), ...
        'ratio_to_tidal_ref_mean', NaN, 'ratio_to_tidal_ref_sd', NaN); %#ok<AGROW>
end
Te = struct2table([erows{:}]);
writetable(Te, fullfile(R.dir, 'E9_ensemble.csv')); disp(Te);

% ---- 2./3. real PEEP trials ---------------------------------------------
rows = {}; srows = {}; metrics = struct(); keep = struct();
rng_boot = RandStream('mt19937ar', 'Seed', E.ens_seed + 1);
for f = 1:numel(ent.files)
    sg = ent.segments{f};
    if isempty(sg), continue; end
    if exist(ent.files{f}, 'file') ~= 2
        warning('IdxUQ:nofile', 'E9: skipping missing file %s', ent.files{f}); continue
    end
    [~, fname] = fileparts(ent.files{f});
    V  = idx_load_frames(ent.files{f}, ent, ops.M);
    vr = mean(V(:, 1:min(E5.ref_frames, size(V, 2))), 2);
    D  = V - vr;
    T  = idx_breath_table(D, ops, cfgd, ent.fs);
    dI = D(:, T.ins); dE = D(:, T.exp);
    J  = size(sg, 1);
    bseg = zeros(1, T.n);
    for j = 1:J, bseg(T.ins >= sg(j, 1) & T.ins <= sg(j, 2)) = j; end
    k = bseg > 0; dI = dI(:, k); dE = dE(:, k); bseg = bseg(k);
    eG = aT * dE; tvG = aT * (dI - dE);
    peep = sg(:, 3)'; limb = sg(:, 4)';

    EEL = eeli_rel(eG, tvG, bseg, J);
    % amplitudes of the real data changes
    b1   = bseg == 1;
    rhoT = norm(mean(dI(:, b1) - dE(:, b1), 2)) / norm(vr);
    rhoN = nan(1, J);
    for j = 2:J
        bj = bseg == j;
        if any(bj), rhoN(j) = norm(mean(dE(:, bj), 2) - mean(dE(:, b1), 2)) / norm(vr); end
    end
    [F, cm, ex] = factors(rhoN, rhoT, gN, rN, gT, rT, cN, cT);
    F05 = factors(0.5 * rhoN, 0.5 * rhoT, gN, rN, gT, rT, cN, cT);
    F2  = factors(2 * rhoN, 2 * rhoT, gN, rN, gT, rT, cN, cT);

    % bootstrap replicates, raw and corrected (one draw per replicate)
    Eb = nan(E5.n_boot, J); Cb = Eb;
    for b = 1:E5.n_boot
        ix = zeros(1, 0);
        for j = 1:J
            bj = find(bseg == j);
            if isempty(bj), continue; end
            Lb = min(E5.block_len, max(1, floor(numel(bj) / 2)));   % as E5
            ix = [ix, bj(idx_block_boot(numel(bj), Lb))]; %#ok<AGROW>
        end
        Eb(b, :) = eeli_rel(eG(ix), tvG(ix), bseg(ix), J);
        Cb(b, :) = Eb(b, :) .* F(randi(rng_boot, E.n_ens), :);
    end
    Fm = mean(F, 1, 'omitnan'); Fs = std(F, 0, 1, 'omitnan');
    Cp = EEL .* Fm;
    for j = 1:J
        qr = idx_quantile(Eb(:, j), [a 1 - a]); qc = idx_quantile(Cb(:, j), [a 1 - a]);
        rows{end+1} = struct('file', fname, 'seg', j, 'peep', peep(j), 'limb', limb(j), ...
            'point', EEL(j), 'boot_lo', qr(1), 'boot_hi', qr(2), ...
            'rho_data', rhoN(j), 'amp_matched', cm(j), 'extrap', ex(j), ...
            'F_mean', Fm(j), 'F_sd', Fs(j), 'corr_point', Cp(j), ...
            'corr_lo', qc(1), 'corr_hi', qc(2), ...
            'corr_point_rho05', EEL(j) * mean(F05(:, j), 'omitnan'), ...
            'corr_point_rho2',  EEL(j) * mean(F2(:, j), 'omitnan')); %#ok<AGROW>
    end

    % hysteresis and Spearman rho per limb, raw / corrected
    [hR, rR] = trend(EEL, peep, limb);
    [hC, rC] = trend(Cp, peep, limb);
    Hb = nan(E5.n_boot, 2); Rb = nan(E5.n_boot, 2, 2);
    for b = 1:E5.n_boot
        [Hb(b, 1), Rb(b, :, 1)] = trend(Eb(b, :), peep, limb);
        [Hb(b, 2), Rb(b, :, 2)] = trend(Cb(b, :), peep, limb);
    end
    same = nan(E.n_ens, 2);
    for e = 1:E.n_ens
        [~, re] = trend(EEL .* F(e, :), peep, limb);
        same(e, :) = abs(re - rR) < 1e-12;
    end
    same(:, isnan(rR)) = NaN;
    qh = [idx_quantile(Hb(:, 1), [a 1 - a]); idx_quantile(Hb(:, 2), [a 1 - a])];
    fr1 = mean(Rb(:, :, 2) > 1 - 1e-12, 1); fr1(isnan(rR)) = NaN;   % corrected rho = 1
    tex = rhoT > min(rT(:, end)) || rhoT < max(rT(:, 1));          % tidal amplitude clamped
    srows{end+1} = struct('file', fname, 'rhoT_data', rhoT, ...
        'amp_tidal_matched', mean(cm_tidal(rhoT, rT, cT), 'omitnan'), ...
        'tidal_extrap', tex, 'n_extrap', nnz(ex), 'hyst_raw', hR, 'hyst_raw_lo', qh(1, 1), 'hyst_raw_hi', qh(1, 2), ...
        'hyst_corr', hC, 'hyst_corr_lo', qh(2, 1), 'hyst_corr_hi', qh(2, 2), ...
        'rho_limb1_raw', rR(1), 'rho_limb2_raw', rR(2), ...
        'rho_limb1_corr', rC(1), 'rho_limb2_corr', rC(2), ...
        'frac_boot_rho1_limb1_corr', fr1(1), 'frac_boot_rho1_limb2_corr', fr1(2), ...
        'frac_draws_same_rho_limb1', mean(same(:, 1)), ...
        'frac_draws_same_rho_limb2', mean(same(:, 2)), ...
        'F_max_mean', max(Fm(2:end)), 'F_min_mean', min(Fm(2:end))); %#ok<AGROW>
    fprintf('E9 %s: hysteresis raw %.2f -> corrected %.2f [%.2f, %.2f]; factor %.2f-%.2f; extrap %d\n', ...
        fname, hR, hC, qh(2, 1), qh(2, 2), min(Fm(2:end)), max(Fm(2:end)), nnz(ex));
    fn = matlab.lang.makeValidName(fname);
    metrics.(fn).hyst_raw  = hR;
    metrics.(fn).hyst_corr = [hC, qh(2, :)];
    metrics.(fn).factor_range = [min(Fm(2:end)), max(Fm(2:end))];
    metrics.(fn).frac_draws_same_rho = mean(same, 1);
    keep.(fn) = struct('EEL', EEL, 'F', F, 'Cb', Cb, 'Eb', Eb, 'rhoN', rhoN, 'rhoT', rhoT);
end
Tr = struct2table([rows{:}]);  writetable(Tr, fullfile(R.dir, 'E9_real_eeli.csv'));
Ts = struct2table([srows{:}]); writetable(Ts, fullfile(R.dir, 'E9_summary.csv'));
disp(Ts);
save(fullfile(R.dir, 'E9_results.mat'), 'keep', 'gN', 'rN', 'gT', 'rT', 'cN', 'cT', ...
    'em', 'et', '-v7');
out = struct('ensemble', Te, 'segments', Tr, 'summary', Ts);
metrics.primary_name  = 'min_frac_draws_same_rho';
metrics.primary_value = min([Ts.frac_draws_same_rho_limb1; Ts.frac_draws_same_rho_limb2], [], 'omitnan');
end

% =========================================================================
function EEL = eeli_rel(eG, tvG, bseg, J)
% E5 definition: (mean EELI_seg - mean EELI_seg1) / mean TVglob_seg1
b1 = bseg == 1; EEL = nan(1, J);
base_e = mean(eG(b1)); base_tv = mean(tvG(b1));
for j = 1:J
    bj = bseg == j;
    if any(bj), EEL(j) = (mean(eG(bj)) - base_e) / base_tv; end
end
end

function [h, rho] = trend(EEL, peep, limb)
% hysteresis (falling - rising limb, mean over common PEEP) and Spearman rho
rho = nan(1, 2);
for l = 1:2
    m = limb == l;
    if nnz(m) >= 3, rho(l) = idx_spearman(peep(m), EEL(m)); end
end
hy = nan(1, 0);
for pp = unique(peep(limb == 2))
    a1 = EEL(limb == 1 & peep == pp); a2 = EEL(limb == 2 & peep == pp);
    if ~isempty(a1) && ~isempty(a2), hy(end+1) = mean(a2) - mean(a1); end %#ok<AGROW>
end
h = mean(hy); if isempty(hy), h = NaN; end
end

function [F, cm, ex] = factors(rhoN, rhoT, gN, rN, gT, rT, cN, cT)
% per draw: data amplitude -> conductivity amplitude -> F = g_T / g_N
ne = size(gN, 1); J = numel(rhoN);
F = nan(ne, J); C = F; ex = false(1, J);
F(:, 1) = 1;                         % segment 1 is the reference (EELI_rel = 0)
ct = cm_tidal(rhoT, rT, cT);
for e = 1:ne
    gt = interp1(cT, gT(e, :), ct(e));
    for j = 2:J
        if isnan(rhoN(j)), continue; end
        r = min(max(rhoN(j), rN(e, 1)), rN(e, end));
        ex(j) = ex(j) || rhoN(j) > rN(e, end);
        C(e, j) = interp1(rN(e, :), cN, r);
        F(e, j) = gt / interp1(cN, gN(e, :), C(e, j));
    end
end
cm = mean(C, 1, 'omitnan');
end

function ct = cm_tidal(rhoT, rT, cT)
ne = size(rT, 1); ct = nan(ne, 1);
for e = 1:ne
    ct(e) = interp1(rT(e, :), cT, min(max(rhoT, rT(e, 1)), rT(e, end)));
end
end
