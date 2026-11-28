function [out, metrics] = E8_real_costa(cfg, R)
%E8_REAL_COSTA  Costa CL / OD / crossing PEEP on the decremental limb of the
%   Dargaville pig data, with noise, breath-bootstrap and bias-shifted
%   model-error intervals.
%
%   Steps used per file: the PEEP-25 plateau (end of the rising limb) and
%   all falling-limb plateaus (data_registry segments, limb 2), i.e. the
%   decremental trial 25 -> 0 cmH2O. Pixel compliance = tidal image /
%   driving pressure (cfg.e8.dp; peak pressure was PEEP + 10 cmH2O).
%   Files without a falling limb in the registry are skipped.
%
%   Model error: ensemble on the pig mesh with the data's electrode
%   numbering and reconstructor (as E7), decremental model of E2
%   (sim_compliance, cfg.e2 curve parameters) evaluated at the real PEEP
%   grid (sim_costa_states). Error = noise-free Costa - exact Costa, per
%   curve fit and quantity -> b_mod, sd_err. Intervals per quantity:
%     noise   q +- z*sd_noise                     (measurement-noise MC)
%     boot    percentile interval over breath resamples within each step
%     shift   (q - b_mod) +- z*sqrt(sd_noise^2 + sd_err^2)
%     shiftb  (q - b_mod) +- z*sqrt(sd_boot^2  + sd_err^2)
%   Caveat: the compliance-curve model (best PEEP 8 ventral -> 16 dorsal,
%   width 6) is the E2 one, not fitted to these animals.
%   Pcross at the edge of the PEEP range (within half a step of the lowest
%   or highest PEEP, or shifted outside the range) is flagged pcross_edge
%   and not shifted: the additive bias of an interior crossing does not
%   apply to a lung that does not collapse (g08 healthy, run costa_real:
%   poly2 Pcross 0.0 -> -1.2 after shifting).
%   Outputs: E8_ensemble.csv, E8_real_costa.csv, E8_results.mat.
%
%   Author: Hoang Nhut Huynh

E = cfg.e8; P1 = cfg.e1; reg = data_registry(); ent = reg.(E.dataset);
z = idx_z(cfg.uq.level); a = (1 - cfg.uq.level) / 2;
[ops, cfgd] = idx_real_setup(ent, cfg, E.method);
peep = sort(E.peep, 'descend'); K = numel(peep); nq = 2 * K + 1;
fits = E.fits; nf = numel(fits);
qn = [arrayfun(@(p) sprintf('CL@%g', p), peep, 'UniformOutput', false), ...
      arrayfun(@(p) sprintf('OD@%g', p), peep, 'UniformOutput', false), {'Pcross'}];

% ---- model-error ensemble on the pig mesh ---------------------------------
fine = [ent.model '_lungs'];
rsE = RandStream('mt19937ar', 'Seed', E.ens_seed);
em = P1.ens_m_range(1)   + diff(P1.ens_m_range)   * rand(rsE, E.n_ens, 1);
et = P1.ens_rot_range(1) + diff(P1.ens_rot_range) * rand(rsE, E.n_ens, 1);
Err = nan(E.n_ens, nf, nq);
for e = 1:E.n_ens
    fF = idx_order_electrodes(idx_make_fmdl(fine, ent, em(e)), ent);
    [tv, qt] = sim_costa_states(fF, ops, cfgd, et(e), peep);
    for f = 1:nf
        Err(e, f, :) = costa_q(tv / E.dp, peep, cfgd, fits{f}) - qt;
    end
end
b  = reshape(mean(Err, 1, 'omitnan'), nf, nq);
se = reshape(std(Err, 0, 1, 'omitnan'), nf, nq);
erows = {};
for f = 1:nf
    for j = 1:nq
        erows{end+1} = struct('fit', fits{f}, 'quantity', qn{j}, 'b_mod', b(f, j), ...
            'sd_err', se(f, j), 'n_valid', nnz(~isnan(Err(:, f, j)))); %#ok<AGROW>
    end
end
Te = struct2table([erows{:}]);
writetable(Te, fullfile(R.dir, 'E8_ensemble.csv'));
fprintf('E8 ensemble (%d draws): b_mod Pcross = %s cmH2O (fits %s)\n', E.n_ens, ...
    mat2str(round(b(:, end)', 2)), strjoin(fits, '/'));

% ---- real decremental trials ----------------------------------------------
rows = {}; metrics = struct(); nfile = 0;
for fi = 1:numel(ent.files)
    sg = ent.segments{fi};
    if isempty(sg) || exist(ent.files{fi}, 'file') ~= 2, continue; end
    use = find((sg(:, 4) == 2) | (sg(:, 4) == 1 & sg(:, 3) == max(sg(:, 3))));
    [pp, o] = sort(sg(use, 3), 'descend'); use = use(o);
    if ~isequal(pp(:)', peep), continue; end          % needs the full 25 -> 0 limb
    V = idx_load_frames(ent.files{fi}, ent, ops.M);
    D = V - mean(V, 2);
    T = idx_breath_table(D, ops, cfgd, ent.fs);
    L = idx_sqrtm(idx_noise_cov(D, '2nd_diff', cfg.uq.shrink));
    dI = cell(1, K); dE = dI;
    for j = 1:K
        s = T.ins >= sg(use(j), 1) & T.ins <= sg(use(j), 2);
        dI{j} = D(:, T.ins(s)); dE{j} = D(:, T.exp(s));
    end
    C0 = comp(dI, dE, ops, E.dp);
    Qn = nan(cfg.uq.n_mc, nf, nq); Qb = nan(E.n_boot, nf, nq); q0 = nan(nf, nq);
    for f = 1:nf, q0(f, :) = costa_q(C0, peep, cfgd, fits{f}); end
    for m = 1:cfg.uq.n_mc
        Cm = comp(cellfun(@(x) x + L * randn(size(x)), dI, 'UniformOutput', false), ...
                  cellfun(@(x) x + L * randn(size(x)), dE, 'UniformOutput', false), ops, E.dp);
        for f = 1:nf, Qn(m, f, :) = costa_q(Cm, peep, cfgd, fits{f}); end
    end
    for bb = 1:E.n_boot
        bI = dI; bE = dE;
        for j = 1:K
            n = size(dI{j}, 2);
            ix = idx_block_boot(n, min(E.block_len, max(1, floor(n / 2))));
            bI{j} = dI{j}(:, ix); bE{j} = dE{j}(:, ix);
        end
        Cb = comp(bI, bE, ops, E.dp);
        for f = 1:nf, Qb(bb, f, :) = costa_q(Cb, peep, cfgd, fits{f}); end
    end
    sdn = reshape(std(Qn, 0, 1, 'omitnan'), nf, nq);
    sdb = reshape(std(Qb, 0, 1, 'omitnan'), nf, nq);
    [~, fname] = fileparts(ent.files{fi});
    hs = min(abs(diff(peep))) / 2;
    for f = 1:nf
        for j = 1:nq
            qb = idx_quantile(Qb(:, f, j), [a 1 - a]);
            ps = q0(f, j) - b(f, j);
            ws = z * sqrt(sdn(f, j)^2 + se(f, j)^2); wb = z * sqrt(sdb(f, j)^2 + se(f, j)^2);
            edge = false;
            if j == nq                                  % Pcross
                edge = isnan(q0(f, j)) || q0(f, j) <= min(peep) + hs || ...
                       q0(f, j) >= max(peep) - hs || ps < min(peep) || ps > max(peep);
                if edge, ps = NaN; end
            end
            rows{end+1} = struct('file', fname, 'fit', fits{f}, 'quantity', qn{j}, ...
                'point', q0(f, j), 'sd_noise', sdn(f, j), 'sd_boot', sdb(f, j), ...
                'b_mod', b(f, j), 'sd_err', se(f, j), ...
                'noise_lo', q0(f, j) - z * sdn(f, j), 'noise_hi', q0(f, j) + z * sdn(f, j), ...
                'boot_lo', qb(1), 'boot_hi', qb(2), 'point_shift', ps, ...
                'shift_lo', ps - ws, 'shift_hi', ps + ws, ...
                'shiftb_lo', ps - wb, 'shiftb_hi', ps + wb, ...
                'excl_noise', ifelse(edge, NaN, double(abs(b(f, j)) > z * sdn(f, j))), ...
                'pcross_edge', edge); %#ok<AGROW>
        end
        fn = matlab.lang.makeValidName([fname '_' fits{f}]);
        metrics.(fn).Pcross = [q0(f, end), rows{end}.point_shift];   % NaN = edge, not shifted
        metrics.(fn).Pcross_shift_hw = z * sqrt(sdn(f, end)^2 + se(f, end)^2);
    end
    nfile = nfile + 1;
    pso = cellfun(@(r) r.point_shift, rows(end - (nf - 1) * nq : nq : end));
    fprintf('E8 %s: Pcross %s (fits %s), after shift %s (NaN = at the PEEP-range edge)\n', fname, ...
        mat2str(round(q0(:, end)', 1)), strjoin(fits, '/'), mat2str(round(pso, 1)));
end
Tr = struct2table([rows{:}]);
writetable(Tr, fullfile(R.dir, 'E8_real_costa.csv'));
disp(Tr(strcmp(Tr.quantity, 'Pcross'), {'file', 'fit', 'point', 'noise_lo', 'noise_hi', ...
    'boot_lo', 'boot_hi', 'point_shift', 'shift_lo', 'shift_hi', 'pcross_edge'}));
save(fullfile(R.dir, 'E8_results.mat'), 'Err', 'em', 'et', 'b', 'se', 'peep', 'fits', '-v7');
out = struct('ensemble', Te, 'real', Tr);
metrics.files_analysed = nfile;
metrics.primary_name  = 'frac_noise_interval_excludes_shifted_point';
metrics.primary_value = mean(Tr.excl_noise, 'omitnan');
end

% =========================================================================
function C = comp(dI, dE, ops, dp)
% pixel compliance per step from end-insp / end-exp frames
K = numel(dI); C = nan(size(ops.A, 1), K);
for j = 1:K, C(:, j) = ops.A * mean(dI{j} - dE{j}, 2) / dp; end
end

function q = costa_q(C, peep, cfg, fit)
[CL, OD, X] = idx_costa(C, peep, cfg.index.costa_roi_frac, fit);
q = [CL, OD, X];
end

function y = ifelse(c, a, b)
if c, y = a; else, y = b; end
end
