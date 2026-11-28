function [out, metrics] = E3_real_noise_check(cfg, R)
%E3_REAL_NOISE_CHECK  Key check on real data: predicted vs observed per-breath SD.
%   For each item in cfg.e3.items (stable segment of a recording):
%     observed  = SD over breaths of the single-breath GI, CoV, RL, TVglob
%     predicted = SD from the measurement-noise model alone (Gn from second
%                 differences, propagated by perturbation with breath frames fixed)
%     ratio     = observed / predicted
%   ratio ~ 1: breath-to-breath scatter is explained by measurement noise.
%   ratio > 1: physiological variability (or a noise model that is too small).
%   ratio < 1: noise model too large (e.g. cardiac activity counted as noise).
%   Also saves the inspect figure (sign, breath detection, orientation).
%
%   Author: Hoang Nhut Huynh

E = cfg.e3; reg = data_registry();
qn = {'GI', 'CoV', 'RL', 'TVglob'};
rows = {};
ratios = nan(numel(E.items), 4);
for it = 1:numel(E.items)
    item = E.items(it);
    ent  = reg.(item.dataset);
    [ops, cfgd] = idx_real_setup(ent, cfg, E.method);
    file = item.file;
    if strcmp(file, 'ref'), file = ent.ref_file; end
    V = idx_load_frames(file, ent, ops.M);
    if ~isempty(item.frames), V = V(:, item.frames(1):item.frames(2)); end
    D = V - mean(V, 2);

    T  = idx_breath_table(D, ops, cfgd, ent.fs);
    dI = D(:, T.ins); dE = D(:, T.exp); B = T.n;
    Q  = idx_per_breath(dI, dE, ops, cfgd);
    obs = std(Q, 0, 1, 'omitnan');

    L  = idx_sqrtm(idx_noise_cov(D, '2nd_diff', cfg.uq.shrink));
    Qs = nan(cfg.uq.n_mc, B, 4);
    for s = 1:cfg.uq.n_mc
        Qs(s, :, :) = reshape(idx_per_breath(dI + L * randn(size(dI)), ...
                                             dE + L * randn(size(dE)), ops, cfgd), 1, B, 4);
    end
    pred = reshape(mean(std(Qs, 0, 1, 'omitnan'), 2, 'omitnan'), 1, 4);
    ratios(it, :) = obs ./ pred;

    [~, fname] = fileparts(file);
    chk = idx_inspect_save(R, T, ops.A * mean(dI - dE, 2), ops, cfgd, ...
                           sprintf('E3_item%02d', it), fname, ent.fs);

    for i = 1:4
        rows{end+1} = struct('item', it, 'dataset', item.dataset, 'file', fname, ...
            'n_breaths', B, 'index', qn{i}, 'mean', mean(Q(:, i), 'omitnan'), ...
            'obs_sd', obs(i), 'pred_sd', pred(i), 'ratio', ratios(it, i)); %#ok<AGROW>
    end
    f = sprintf('item%02d', it);
    metrics.(f).n_breaths = B;
    metrics.(f).ratio = ratios(it, :);
    metrics.(f).obs_sd = obs;
    metrics.(f).pred_sd = pred;
    metrics.(f).check = chk;
end
Tout = struct2table([rows{:}]);
writetable(Tout, fullfile(R.dir, 'E3_noise_check.csv'));
disp(Tout);

% ---- data-model correspondence checks -----------------------------------
% (1) Reciprocity, data only: with all n^2 adjacent measurements, the matrix
%     R(stim, meas) must be (anti)symmetric if measurement pairs are numbered
%     from electrode 1 for every drive ('no_rotate_meas'); if they start at
%     the driving electrode ('rotate_meas') it is symmetric only after
%     undoing a per-drive shift. asym = ||R - s*R'|| / ||R||, s = +-1.
% (2) Scan of stim_opts (rotate_meas or not) x electrode numbering direction:
%     the TV image's sign is fixed by the breath detection, so tv_pos_frac
%     >= 0.5 by construction; a scrambled correspondence gives ~0.5, the
%     right one clearly more.
item = E.items(1); ent0 = reg.(item.dataset);
file = item.file; if strcmp(file, 'ref'), file = ent0.ref_file; end
if isempty(ent0.format), vv = eidors_readdata(file); else, vv = eidors_readdata(file, ent0.format); end
n = ent0.n_elec; vr = mean(real(double(vv)), 2);
rrow = {};
if numel(vr) == n^2
    R0 = reshape(vr, n, n)';                         % rows = drive, cols = measurement
    dd = abs((1:n)' - (1:n)); mk = min(dd, n - dd) > 1;  % contact-impedance terms excluded
    for k = 0:n-1
        Rk = R0;                % k = 0: measurement pairs numbered from electrode 1
        if k > 0                % k >= 1: numbered from the driving electrode + (k-1)
            for st = 1:n, Rk(st, :) = circshift(R0(st, :), (st - 1) + (k - 1)); end
        end
        Rk = Rk .* mk;          % drop pairs sharing an electrode with the drive
        nr = norm(Rk, 'fro');
        rrow{end+1} = struct('layout', ifelse(k == 0, 'no_rotate', sprintf('rotate_shift%d', k - 1)), ...
            'asym_plus', norm(Rk - Rk', 'fro') / nr, 'asym_minus', norm(Rk + Rk', 'fro') / nr); %#ok<AGROW>
    end
    Trc = struct2table([rrow{:}]);
    Trc.best = min(Trc.asym_plus, Trc.asym_minus);
    Trc = sortrows(Trc, 'best');
    writetable(Trc, fullfile(R.dir, 'E3_reciprocity.csv'));
    disp(Trc(1:min(4, height(Trc)), :));
    metrics.reciprocity_best_layout = Trc.layout{1};
    metrics.reciprocity_best_asym = Trc.best(1);
    metrics.reciprocity_norotate_asym = Trc.best(strcmp(Trc.layout, 'no_rotate'));
end

% (2) An electrode-map scan (r2 of the tidal change in the Jacobian
%     subspace over all 32 rotations/reflections) did not discriminate
%     (r2 ~0.975 for all) and was removed; diag_real_recon showed that the
%     speckle came from too weak regularisation, not from the mapping.

out = struct('table', Tout, 'ratios', ratios);
metrics.index_order = strjoin(qn, ',');
metrics.primary_name = 'median_ratio_CoV';
metrics.primary_value = median(ratios(:, 2), 'omitnan');
end

function y = ifelse(c, a, b)
if c, y = a; else, y = b; end
end
