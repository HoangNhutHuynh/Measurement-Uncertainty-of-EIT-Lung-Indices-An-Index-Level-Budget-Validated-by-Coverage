function [out, metrics] = E7_real_shift(cfg, R)
%E7_REAL_SHIFT  Bias-shifted model-error intervals applied to the pig data.
%   Bridges the simulation result (E1: the bias-shifted interval reaches
%   ~0.95 prior coverage, the noise-only interval does not) to the real data.
%
%   Per dataset (cfg.e7.datasets):
%   1. Ensemble on the PIG mesh with the SAME electrode numbering and
%      reconstructor as the real data (idx_real_setup): n_ens noise-free
%      simulations with shape distortion m and belt rotation drawn from the
%      E1 prior (cfg.e1.ens_m_range / ens_rot_range), data on the finer
%      '<model>_lungs' mesh. Error = noise-free index - target (GI: target
%      = PSF-blurred truth, CoV / RL: truth; as in E1). Gives per index
%      b_mod (mean error) and sd_err (its SD).
%   2. Real recordings: gh_pleural_cavity reference file (all breaths) and
%      every PEEP segment of the Dargaville files that have a segment table.
%      Point estimate = index of the mean tidal image of the unit. Intervals
%        noise        g +- z*sd_noise          (measurement-noise MC)
%        breath       g +- z*sd_breath         (per-breath SD / sqrt(B))
%        shift        (g - b_mod) +- z*sqrt(sd_noise^2 + sd_err^2)
%        shift_breath (g - b_mod) +- z*sqrt(sd_breath^2 + sd_err^2)
%      excl_noise = the noise interval excludes the bias-corrected point.
%   dEELI_rel is not shifted: its model bias comes from forward
%   non-linearity and scales with the EELI amplitude (E1 small_amp), which
%   on the pig data is up to ~20x the simulated one.
%   Caveat: the ensemble uses the synthetic anatomy of sim_anatomy on the
%   pig contour, not the animal's own anatomy.
%   3. Within-recording changes (datasets with PEEP segments): the fixed
%      geometric bias is common to all states of one recording, so a change
%      Delta = g_j - g_1 should carry much less model error than an absolute
%      value. In each ensemble draw (same m, rotation) one cfg.sim field is
%      changed per index (cfg.e7.diff: CoV <- vd_grad, the ventral-dorsal
%      gradient; GI <- patch_sd, the patchiness; vd_grad barely moves GI,
%      run shift_diff) and Delta_hat (reconstructed) is compared with
%      Delta_true (target). Per draw a gain k = sum(Dh.Dt)/sum(Dt.^2)
%      (through the origin) and a residual; over draws: k_mean, k_sd,
%      sd_res. RL is not analysed. *_raw columns: the same against the
%      UNBLURRED truth (for GI this measures how strongly the reconstruction
%      attenuates a change in ventilation heterogeneity; for CoV the target
%      is the unblurred truth anyway). Real pairs (every segment vs segment 1):
%        noise      Delta +- z*sd_n12                      sd_n12^2 = sd_n1^2 + sd_n2^2
%        abs_naive  Delta +- z*sqrt(sd_n12^2 + 2*sd_err^2)  (two absolute intervals)
%        diff       Delta/k_mean +- z*sqrt((sd_n12/k)^2 + (Delta*k_sd/k^2)^2 + (sd_res/k)^2)
%   Outputs: E7_ensemble.csv, E7_real_intervals.csv, E7_diff_model.csv,
%   E7_real_diff.csv, E7_results.mat.
%
%   Author: Hoang Nhut Huynh

E  = cfg.e7; P1 = cfg.e1; reg = data_registry();
z  = idx_z(cfg.uq.level);
qn = {'GI', 'CoV', 'RL'}; nq = numel(qn);
erows = {}; rows = {}; drows = {}; prows = {}; metrics = struct(); keep = struct();
qd = [1 2]; nd = numel(qd);                 % GI, CoV for the differential part

for d = 1:numel(E.datasets)
    dsn = E.datasets{d}; ent = reg.(dsn);
    [ops, cfgd] = idx_real_setup(ent, cfg, E.method);

    % ---- 1. ensemble on the pig mesh ------------------------------------
    RS   = idx_resolution_maps(ops);
    psf  = mean(RS.res_elem, 'omitnan') / sqrt(2 * log(2));
    fine = [ent.model '_lungs'];
    rsE  = RandStream('mt19937ar', 'Seed', E.ens_seed);
    em = P1.ens_m_range(1)   + diff(P1.ens_m_range)   * rand(rsE, E.n_ens, 1);
    et = P1.ens_rot_range(1) + diff(P1.ens_rot_range) * rand(rsE, E.n_ens, 1);
    Err = nan(E.n_ens, nq);
    do_diff = isfield(ent, 'segments');
    Dh = cell(1, nd); Dt = Dh; Dr = Dh;          % Dr: change of the unblurred truth
    for i = 1:nd
        Dh{i} = nan(E.n_ens, numel(E.diff(i).values)); Dt{i} = Dh{i}; Dr{i} = Dh{i};
    end
    for e = 1:E.n_ens
        fF = idx_order_electrodes(idx_make_fmdl(fine, ent, em(e)), ent);
        st = sim_states(fF, cfgd, et(e));
        g  = idx_from_states(st, ops, cfgd);
        gb = sim_truth_blur(st.truth, psf, cfgd);
        Err(e, :) = [g.GI - gb.GI, g.CoV - st.truth.g.CoV, g.RL - st.truth.g.RL];
        if ~do_diff, continue; end
        for i = 1:nd
            for c = 1:numel(E.diff(i).values)
                cB = cfgd; cB.sim.(E.diff(i).field) = E.diff(i).values(c);
                sB = sim_states(fF, cB, et(e));
                gB = idx_from_states(sB, ops, cB);
                if qd(i) == 1                       % GI: blurred-truth target
                    bB = sim_truth_blur(sB.truth, psf, cB);
                    Dh{i}(e, c) = gB.GI - g.GI;  Dt{i}(e, c) = bB.GI - gb.GI;
                    Dr{i}(e, c) = sB.truth.g.GI - st.truth.g.GI;
                else                                % CoV: truth target
                    Dh{i}(e, c) = gB.CoV - g.CoV;
                    Dt{i}(e, c) = sB.truth.g.CoV - st.truth.g.CoV;  Dr{i}(e, c) = Dt{i}(e, c);
                end
            end
        end
    end
    b  = mean(Err, 1, 'omitnan');
    se = std(Err, 0, 1, 'omitnan');
    fprintf('E7 %s ensemble (%d draws): b_mod GI %.3f CoV %.2f RL %.3f\n', ...
        dsn, E.n_ens, b(1), b(2), b(3));
    for i = 1:nq
        erows{end+1} = struct('dataset', dsn, 'index', qn{i}, 'b_mod', b(i), ...
            'sd_err', se(i), 'rms_err', sqrt(mean(Err(:, i).^2, 'omitnan')), ...
            'psf_sigma', psf); %#ok<AGROW>
    end

    if do_diff
        km = nan(1, nd); ks = km; sr = km; sdd = km;
        for i = 1:nd
            h = Dh{i}; t = Dt{i};
            k = sum(h .* t, 2, 'omitnan') ./ sum(t.^2, 2, 'omitnan');   % per draw
            km(i) = mean(k, 'omitnan'); ks(i) = std(k, 'omitnan');
            sr(i) = std(reshape(h - k .* t, [], 1), 'omitnan');
            sdd(i) = std(reshape(h - t, [], 1), 'omitnan');
            tr = Dr{i}; kr = sum(h .* tr, 2, 'omitnan') ./ sum(tr.^2, 2, 'omitnan');
            drows{end+1} = struct('dataset', dsn, 'index', qn{qd(i)}, ...
                'contrast', E.diff(i).field, ...
                'k_mean_raw', mean(kr, 'omitnan'), 'k_sd_raw', std(kr, 'omitnan'), ...
                'mean_abs_delta_true_raw', mean(abs(tr(:)), 'omitnan'), ...
                'mean_abs_delta_hat', mean(abs(h(:)), 'omitnan'), ...
                'k_mean', km(i), ...
                'k_sd', ks(i), 'sd_res', sr(i), 'sd_err_delta_raw', sdd(i), ...
                'sd_err_abs', se(qd(i)), 'mean_abs_delta_true', mean(abs(t(:)), 'omitnan')); %#ok<AGROW>
        end
        fprintf('E7 %s differential: k GI %.2f+-%.2f, CoV %.2f+-%.2f; sd_res GI %.4f CoV %.3f\n', ...
            dsn, km(1), ks(1), km(2), ks(2), sr(1), sr(2));
    end

    % ---- 2. real recordings ---------------------------------------------
    U = real_units(ent);
    excl = nan(numel(U), nq); rb = excl;
    UG = nan(numel(U), nq); US = UG;            % point and noise SD per unit
    lastfile = '';
    for u = 1:numel(U)
        if exist(U(u).file, 'file') ~= 2
            warning('IdxUQ:nofile', 'E7: skipping missing file %s', U(u).file); continue
        end
        if ~strcmp(U(u).file, lastfile)
            V  = idx_load_frames(U(u).file, ent, ops.M);
            D  = V - mean(V, 2);
            T  = idx_breath_table(D, ops, cfgd, ent.fs);
            L  = idx_sqrtm(idx_noise_cov(D, '2nd_diff', cfg.uq.shrink));
            lastfile = U(u).file;
        end
        if isempty(U(u).frames), sel = true(1, T.n);
        else, sel = T.ins >= U(u).frames(1) & T.ins <= U(u).frames(2);
        end
        nb = nnz(sel); if nb < 2, continue; end
        dI = D(:, T.ins(sel)); dE = D(:, T.exp(sel));
        g  = idx_from_tv(ops.A * mean(dI - dE, 2), ops, cfgd);
        gh = [g.GI, g.CoV, g.RL];
        Gs = nan(cfg.uq.n_mc, nq);
        for s = 1:cfg.uq.n_mc
            gs = idx_from_tv(ops.A * mean((dI + L * randn(size(dI))) - ...
                                          (dE + L * randn(size(dE))), 2), ops, cfgd);
            Gs(s, :) = [gs.GI, gs.CoV, gs.RL];
        end
        sdn = std(Gs, 0, 1, 'omitnan');
        Q   = idx_per_breath(dI, dE, ops, cfgd);
        sdb = std(Q(:, 1:nq), 0, 1, 'omitnan') / sqrt(nb);
        UG(u, :) = gh; US(u, :) = sdn;
        for i = 1:nq
            gs_ = gh(i) - b(i);
            wn = z * sdn(i); wb = z * sdb(i);
            ws = z * sqrt(sdn(i)^2 + se(i)^2); wsb = z * sqrt(sdb(i)^2 + se(i)^2);
            excl(u, i) = abs(b(i)) > wn;
            rb(u, i)   = abs(b(i)) / max(wn, eps);
            rows{end+1} = struct('dataset', dsn, 'unit', U(u).label, 'n_breaths', nb, ...
                'index', qn{i}, 'point', gh(i), 'point_shift', gs_, ...
                'sd_noise', sdn(i), 'sd_breath', sdb(i), 'b_mod', b(i), 'sd_err', se(i), ...
                'noise_lo', gh(i) - wn, 'noise_hi', gh(i) + wn, ...
                'breath_lo', gh(i) - wb, 'breath_hi', gh(i) + wb, ...
                'shift_lo', gs_ - ws, 'shift_hi', gs_ + ws, ...
                'shiftb_lo', gs_ - wsb, 'shiftb_hi', gs_ + wsb, ...
                'excl_noise', excl(u, i), 'bias_over_hw_noise', rb(u, i)); %#ok<AGROW>
        end
    end
    % ---- 3. within-recording changes ------------------------------------
    if do_diff
        files = {U.file};
        for fl = unique(files(~cellfun(@isempty, {U.frames})), 'stable')
            iu = find(strcmp(files, fl{1}) & [U.seg] > 0 & ~isnan(UG(:, 1))');
            i1 = iu([U(iu).seg] == 1);
            if isempty(i1), continue; end
            for u = iu(iu ~= i1)
                for i = 1:nd
                    q  = qd(i);
                    dl = UG(u, q) - UG(i1, q);
                    s12 = sqrt(US(u, q)^2 + US(i1, q)^2);
                    wn = z * s12;
                    wa = z * sqrt(s12^2 + 2 * se(q)^2);
                    dc = dl / km(i);
                    wd = z * sqrt((s12 / km(i))^2 + (dl * ks(i) / km(i)^2)^2 + (sr(i) / km(i))^2);
                    prows{end+1} = struct('dataset', dsn, 'pair', ...
                        [U(u).label ' - seg1'], 'index', qn{q}, 'delta', dl, ...
                        'delta_corr', dc, 'hw_noise', wn, 'hw_abs_naive', wa, 'hw_diff', wd, ...
                        'sig_noise', abs(dl) > wn, 'sig_abs_naive', abs(dl) > wa, ...
                        'sig_diff', abs(dc) > wd); %#ok<AGROW>
                end
            end
        end
    end

    f = matlab.lang.makeValidName(dsn);
    metrics.(f).b_mod = b; metrics.(f).sd_err = se;
    if do_diff
        metrics.(f).k_mean = km; metrics.(f).k_sd = ks; metrics.(f).sd_res = sr;
    end
    metrics.(f).frac_excl_noise = mean(excl, 1, 'omitnan');
    metrics.(f).median_bias_over_hw_noise = median(rb, 1, 'omitnan');
    metrics.(f).n_units = nnz(any(~isnan(excl), 2));
    keep.(f) = struct('Err', Err, 'em', em, 'et', et, 'b', b, 'se', se);
    keep.(f).Dh = Dh; keep.(f).Dt = Dt; keep.(f).Dr = Dr;
end

Te = struct2table([erows{:}]);
writetable(Te, fullfile(R.dir, 'E7_ensemble.csv')); disp(Te);
Tr = struct2table([rows{:}]);
writetable(Tr, fullfile(R.dir, 'E7_real_intervals.csv'));
S = groupsummary(Tr, {'dataset', 'index'}, 'mean', {'excl_noise', 'bias_over_hw_noise', ...
    'sd_noise', 'sd_breath', 'sd_err'});
disp(S);
if ~isempty(drows)
    Td = struct2table([drows{:}]); writetable(Td, fullfile(R.dir, 'E7_diff_model.csv')); disp(Td);
    Tp = struct2table([prows{:}]); writetable(Tp, fullfile(R.dir, 'E7_real_diff.csv'));
    Sp = groupsummary(Tp, {'dataset', 'index'}, {'mean', 'median'}, ...
        {'hw_noise', 'hw_abs_naive', 'hw_diff', 'sig_noise', 'sig_abs_naive', 'sig_diff'});
    disp(Sp);
end
save(fullfile(R.dir, 'E7_results.mat'), 'keep', '-v7');
out = struct('ensemble', Te, 'intervals', Tr);
metrics.primary_name  = 'frac_units_noise_interval_excludes_shifted_point';
metrics.primary_value = mean(Tr.excl_noise, 'omitnan');
end

% =========================================================================
function U = real_units(ent)
% units to analyse: whole reference file, or every PEEP segment
U = struct('file', {}, 'label', {}, 'frames', {}, 'seg', {});
if isfield(ent, 'ref_file')
    [~, nm] = fileparts(ent.ref_file);
    U(end+1) = struct('file', ent.ref_file, 'label', nm, 'frames', [], 'seg', 0);
end
if isfield(ent, 'segments')
    for f = 1:numel(ent.files)
        sg = ent.segments{f};
        [~, nm] = fileparts(ent.files{f});
        for j = 1:size(sg, 1)
            U(end+1) = struct('file', ent.files{f}, 'label', ...
                sprintf('%s_seg%d_peep%g_limb%d', nm, j, sg(j, 3), sg(j, 4)), ...
                'frames', sg(j, 1:2), 'seg', j); %#ok<AGROW>
        end
    end
end
end
