function [out, metrics] = E6_sim_harmonize(cfg, R)
%E6_SIM_HARMONIZE  Does a common target PSF make indices agree across devices?
%   Two simulated "devices" (default: 16 electrodes adjacent vs 32 electrodes
%   skip-4) image the same random anatomies. Each device is reconstructed
%   (a) with its own GN operator and (b) with the harmonised operator of
%   idx_harmonized_ops (same Gaussian target PSF for both devices).
%   Claim tested
%   C8  harmonisation reduces the between-device index gap |g_dev1 - g_dev2|
%       at an acceptable noise cost (noise SD of the index).
%   Simulation only: the three real healthy-volunteer datasets (Swisstom,
%   Midas, Draeger) are not wired in - see README.
%
%   Author: Hoang Nhut Huynh

E = cfg.e6; nd = numel(E.dev);
names = idx_names(); ni = numel(names);
fi = cell(1, nd); ff = fi; ops = fi; opsH = fi; Gn = fi; ST1 = fi;
for d = 1:nd
    fi{d}  = idx_make_fmdl(E.dev(d).model, E.dev(d), 0);
    ff{d}  = idx_make_fmdl(E.dev(d).model_fine, E.dev(d), E.aspect_m);
    ops{d} = idx_make_ops(E.method, fi{d}, cfg);
end

rs = RandStream('mt19937ar', 'Seed', E.anat_seed);
na = E.n_anat;
G  = nan(na, nd, 2, ni);           % anatomy x device x {plain, harm} x index
Gt = nan(na, ni);
for a = 1:na
    c = cfg;
    c.sim.vd_grad     = E.vd_grad_range(1) + diff(E.vd_grad_range) * rand(rs);
    c.sim.left_factor = E.left_range(1)    + diff(E.left_range)    * rand(rs);
    c.sim.patch_seed  = E.anat_seed + a;
    for d = 1:nd
        st = sim_states(ff{d}, c);
        if a == 1
            [~, Gn{d}] = sim_noise_model(st.v_ins - st.v_exp, c, E.snr_db);
            opsH{d} = idx_harmonized_ops(ops{d}, Gn{d}, cfg);
            ST1{d}  = st;
        end
        G(a, d, 1, :) = idx_vec(idx_from_states(st, ops{d}, cfg));
        G(a, d, 2, :) = idx_vec(idx_from_states(st, opsH{d}, cfg));
    end
    Gt(a, :) = idx_vec(st.truth.g);
    fprintf('E6 anatomy %d/%d\n', a, na);
end

% ---- noise SD of the indices (anatomy 1, B breaths averaged) -------------
nsd = nan(nd, 2, ni);
for d = 1:nd
    L = idx_sqrtm(Gn{d}); M = size(L, 1); f = 1 / sqrt(E.n_breaths);
    for v = 1:2
        if v == 1, o = ops{d}; else, o = opsH{d}; end
        X = nan(cfg.uq.n_mc, ni);
        for s = 1:cfg.uq.n_mc
            st = ST1{d};
            st.v_exp  = st.v_exp  + f * L * randn(M, 1);
            st.v_ins  = st.v_ins  + f * L * randn(M, 1);
            st.v_expB = st.v_expB + f * L * randn(M, 1);
            X(s, :) = idx_vec(idx_from_states(st, o, cfg));
        end
        nsd(d, v, :) = reshape(std(X, 0, 1, 'omitnan'), 1, 1, ni);
    end
end

% ---- summaries -----------------------------------------------------------
gap = reshape(mean(abs(G(:, 1, :, :) - G(:, 2, :, :)), 1, 'omitnan'), 2, ni);
err = nan(nd, 2, ni);
for d = 1:nd
    err(d, :, :) = reshape(mean(abs(reshape(G(:, d, :, :), na, 2, ni) - reshape(Gt, na, 1, ni)), 1, 'omitnan'), 1, 2, ni);
end

% ---- PSF summary per device and operator (always) -----------------------
lbl = {'own GN', 'harmonised'};
psf = nan(nd, 2, 2);                 % device x {plain, harm} x {mean PE, mean radius}
for d = 1:nd
    for v = 1:2
        if v == 1, o = ops{d}; else, o = opsH{d}; end
        RS = idx_resolution_maps(o);
        psf(d, v, :) = [mean(RS.pe_elem, 'omitnan'), mean(RS.res_elem, 'omitnan')];
    end
end

% ---- figures (only when cfg.run.save_figs) --------------------------------
if cfg.run.save_figs
    fh = idx_fig(cfg, 'Position', [50 50 280*ni 560]);
    for v = 1:2
        for i = 1:ni
            subplot(2, ni, (v - 1) * ni + i);
            x = G(:, 1, v, i); y = G(:, 2, v, i);
            plot(x, y, 'o'); hold on;
            lim = [min([x; y]) max([x; y])];
            if all(isfinite(lim)) && diff(lim) > 0, plot(lim, lim, 'k--'); end
            xlabel('device 1'); ylabel('device 2');
            title(sprintf('%s, %s: mean gap %.3g', names{i}, lbl{v}, gap(v, i)));
        end
    end
    runlog_savefig(R, fh, 'E6_device_agreement');

    fh = idx_fig(cfg, 'Position', [50 50 300*2*nd 560]);
    for d = 1:nd
        for v = 1:2
            if v == 1, o = ops{d}; else, o = opsH{d}; end
            RS = idx_resolution_maps(o);
            col = (d - 1) * 2 + v;
            idx_show(RS.res_pix, o, subplot(2, 2*nd, col), sprintf('dev%d %s: radius', d, lbl{v}));
            idx_show(RS.pe_pix,  o, subplot(2, 2*nd, 2*nd + col), 'position error');
        end
    end
    runlog_savefig(R, fh, 'E6_resolution_maps');
end

out = struct('G', G, 'Gt', Gt, 'gap', gap, 'err', err, 'noise_sd', nsd, 'psf', psf, 'names', {names});
save(fullfile(R.dir, 'E6_results.mat'), '-struct', 'out');

metrics.index_order = strjoin(names, ',');
metrics.gap_plain = gap(1, :);
metrics.gap_harm  = gap(2, :);
for d = 1:nd
    metrics.(sprintf('dev%d', d)).err_plain = reshape(err(d, 1, :), 1, ni);
    metrics.(sprintf('dev%d', d)).err_harm  = reshape(err(d, 2, :), 1, ni);
    metrics.(sprintf('dev%d', d)).noise_sd_plain = reshape(nsd(d, 1, :), 1, ni);
    metrics.(sprintf('dev%d', d)).noise_sd_harm  = reshape(nsd(d, 2, :), 1, ni);
    metrics.(sprintf('dev%d', d)).psf_pe_plain_harm     = psf(d, :, 1);
    metrics.(sprintf('dev%d', d)).psf_radius_plain_harm = psf(d, :, 2);
end
metrics.primary_name  = 'CoV_gap_harm_over_plain';
metrics.primary_value = gap(2, 2) / gap(1, 2);
end
