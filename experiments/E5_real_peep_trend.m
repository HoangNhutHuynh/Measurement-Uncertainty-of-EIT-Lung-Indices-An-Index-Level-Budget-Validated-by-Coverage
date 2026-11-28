function [out, metrics] = E5_real_peep_trend(cfg, R)
%E5_REAL_PEEP_TREND  EELI, CoV and GI per PEEP step with intervals.
%   Datasets: dargaville_icm2010, if_peep_ali (data_registry).
%   Per file and PEEP segment:
%     EELI_rel = (mean EELI_seg - mean EELI_seg1) / mean TVglob_seg1
%     CoV, GI of the mean tidal image of the segment
%   Per limb (1 = increasing, 2 = decreasing PEEP):
%     Spearman rho of EELI_rel and of CoV against PEEP
%   Intervals: moving-block bootstrap of breaths within each segment, plus
%   the SD implied by the measurement-noise model alone.
%   INSPECT mode: if a file has no segment table, only the EELI trace is
%   saved (E5_eeli_fileNN.csv; PNG too if cfg.run.save_figs) so that the
%   step boundaries can be read off and typed into data_registry.m; the run
%   is logged as INSPECT.
%
%   Author: Hoang Nhut Huynh

E = cfg.e5; reg = data_registry(); ent = reg.(E.dataset);
[ops, cfgd] = idx_real_setup(ent, cfg, E.method);
aT = sum(ops.A, 1);
a  = (1 - cfg.uq.level) / 2;
rows = {}; metrics = struct(); n_done = 0; first_fn = '';

for f = 1:numel(ent.files)
    if exist(ent.files{f}, 'file') ~= 2
        warning('IdxUQ:nofile', 'E5: skipping missing file %s', ent.files{f});
        continue
    end
    V = idx_load_frames(ent.files{f}, ent, ops.M);
    D = V - mean(V(:, 1:min(E.ref_frames, size(V, 2))), 2);
    T = idx_breath_table(D, ops, cfgd, ent.fs);
    dI = D(:, T.ins); dE = D(:, T.exp);
    [~, fname] = fileparts(ent.files{f});

    % EELI trace as numbers: read the PEEP step boundaries from this CSV
    % (plot frame_exp vs eeli in any tool) instead of from a saved image
    writetable(table(T.exp(:), (aT * dE)', T.ins(:), (aT * dI)', ...
        'VariableNames', {'frame_exp', 'eeli', 'frame_ins', 'end_insp'}), ...
        fullfile(R.dir, sprintf('E5_eeli_file%02d.csv', f)));
    sg = ent.segments{f};
    if cfg.run.save_figs
        fh = idx_fig(cfgd, 'Position', [50 50 1100 380]);
        plot(T.exp, aT * dE, 'b.-'); hold on;
        plot(T.ins, aT * dI, 'r.');
        xlabel('frame'); ylabel('global \DeltaZ (a.u.)');
        legend({'EELI (end-exp)', 'end-insp'}, 'Location', 'best');
        title([fname ': read PEEP step boundaries (frames) from this trace'], 'Interpreter', 'none');
        for j = 1:size(sg, 1), xline(sg(j, 1), 'g-'); xline(sg(j, 2), 'k:'); end
        runlog_savefig(R, fh, sprintf('E5_inspect_file%02d', f));
    end
    if isempty(sg), continue; end

    bseg = zeros(1, T.n);
    for j = 1:size(sg, 1)
        bseg(T.ins >= sg(j, 1) & T.ins <= sg(j, 2)) = j;
    end
    keep = bseg > 0;
    dI = dI(:, keep); dE = dE(:, keep); bseg = bseg(keep);
    L = idx_sqrtm(idx_noise_cov(D, '2nd_diff', cfg.uq.shrink));

    [val, names] = seg_stats(dI, dE, bseg, sg, ops, cfgd);
    nv = numel(val);
    Vb = nan(E.n_boot, nv);
    for b = 1:E.n_boot
        ix = zeros(1, 0);
        for j = 1:size(sg, 1)
            bj = find(bseg == j);
            if isempty(bj), continue; end
            % segments hold only 2-7 breaths: with block_len >= n every
            % resample was the segment itself (zero-width intervals, run
            % real_v3), so the block length is capped at n/2
            Lb = min(E.block_len, max(1, floor(numel(bj) / 2)));
            ix = [ix, bj(idx_block_boot(numel(bj), Lb))]; %#ok<AGROW>
        end
        Vb(b, :) = seg_stats(dI(:, ix), dE(:, ix), bseg(ix), sg, ops, cfgd);
    end
    Vn = nan(cfg.uq.n_mc, nv);
    for m = 1:cfg.uq.n_mc
        Vn(m, :) = seg_stats(dI + L * randn(size(dI)), dE + L * randn(size(dE)), ...
                             bseg, sg, ops, cfgd);
    end
    noise_sd = std(Vn, 0, 1, 'omitnan');
    % exact one-sided permutation p of each Spearman rho (all orderings of
    % the segment values within a limb), and breaths per segment
    [pv, pn] = rho_perm_p(val, sg);
    nbs = arrayfun(@(j) nnz(bseg == j), 1:size(sg, 1));
    val = [val, pv, nbs]; names = [names, pn, ...
        arrayfun(@(j) sprintf('nbreaths_seg%d', j), 1:size(sg, 1), 'UniformOutput', false)];
    Vb = [Vb, nan(E.n_boot, numel(pv) + numel(nbs))];
    noise_sd = [noise_sd, nan(1, numel(pv) + numel(nbs))];
    nv = numel(val);
    for j = 1:nv
        q = idx_quantile(Vb(:, j), [a 1 - a]);
        rows{end+1} = struct('file', fname, 'quantity', names{j}, 'point', val(j), ...
            'boot_lo', q(1), 'boot_hi', q(2), 'noise_sd', noise_sd(j)); %#ok<AGROW>
    end
    fn = sprintf('file%02d', f);
    for nm = {'rhoEELI_limb1', 'rhoEELI_limb2', 'rhoCoV_limb1', 'rhoCoV_limb2'}
        j = find(strcmp(names, nm{1}), 1);
        metrics.(fn).(nm{1}) = [val(j), idx_quantile(Vb(:, j), [a 1 - a])];
    end
    if n_done == 0, first_fn = fn; end
    n_done = n_done + 1;
end

if isempty(rows)
    out = struct();
    metrics.status = 'INSPECT';
    fprintf(['E5: no segment tables yet. Read the steps from E5_eeli_file*.csv in %s,\n', ...
             'fill ent.segments in data_registry.m and run again.\n'], R.dir);
    return
end
Tout = struct2table([rows{:}]);
writetable(Tout, fullfile(R.dir, 'E5_peep_trend.csv'));
disp(Tout);
out = struct('table', Tout);
metrics.files_analysed = n_done;
metrics.primary_name  = [first_fn '.rhoEELI_limb1'];
metrics.primary_value = metrics.(first_fn).rhoEELI_limb1(1);
end

% =========================================================================
function [val, names] = seg_stats(dI, dE, bseg, sg, ops, cfg)
aT = sum(ops.A, 1); J = size(sg, 1);
eG = aT * dE; tvG = aT * (dI - dE);
b1 = bseg == 1;
base_e = mean(eG(b1)); base_tv = mean(tvG(b1));
EEL = nan(1, J); CoV = EEL; GI = EEL;
for j = 1:J
    bj = bseg == j;
    if ~any(bj), continue; end
    EEL(j) = (mean(eG(bj)) - base_e) / base_tv;
    g = idx_from_tv(ops.A * mean(dI(:, bj) - dE(:, bj), 2), ops, cfg);
    CoV(j) = g.CoV; GI(j) = g.GI;
end
peep = sg(:, 3)'; limb = sg(:, 4)';
rho = nan(1, 4);
for l = 1:2
    m = limb == l;
    if nnz(m) >= 3
        rho(l)     = idx_spearman(peep(m), EEL(m));
        rho(2 + l) = idx_spearman(peep(m), CoV(m));
    end
end
% hysteresis: falling minus rising limb at the PEEP levels both limbs have
hy = nan(1, 0);
for pp = unique(peep(limb == 2))
    a1 = EEL(limb == 1 & peep == pp); a2 = EEL(limb == 2 & peep == pp);
    if ~isempty(a1) && ~isempty(a2), hy(end+1) = mean(a2) - mean(a1); end %#ok<AGROW>
end
val = [EEL, CoV, GI, rho, mean(hy)];
lab = @(t) arrayfun(@(j) sprintf('%s_seg%d_peep%g', t, j, peep(j)), 1:J, 'UniformOutput', false);
names = [lab('EELIrel'), lab('CoV'), lab('GI'), ...
         {'rhoEELI_limb1', 'rhoEELI_limb2', 'rhoCoV_limb1', 'rhoCoV_limb2', 'hystEELI_mean'}];
end

function [p, names] = rho_perm_p(val, sg)
% exact one-sided p (rho >= observed for EELI; |rho| >= |observed| for CoV)
J = size(sg, 1); EEL = val(1:J); CoV = val(J+1:2*J);
peep = sg(:, 3)'; limb = sg(:, 4)';
p = nan(1, 4);
for l = 1:2
    m = find(limb == l);
    if numel(m) < 3, continue; end
    P = perms(1:numel(m));
    rE = idx_spearman(peep(m), EEL(m)); rC = idx_spearman(peep(m), CoV(m));
    sE = zeros(size(P, 1), 1); sC = sE;
    for i = 1:size(P, 1)
        sE(i) = idx_spearman(peep(m), EEL(m(P(i, :))));
        sC(i) = idx_spearman(peep(m), CoV(m(P(i, :))));
    end
    p(l)     = mean(sE >= rE - 1e-12);
    p(2 + l) = mean(abs(sC) >= abs(rC) - 1e-12);
end
names = {'p_rhoEELI_limb1', 'p_rhoEELI_limb2', 'p_rhoCoV_limb1', 'p_rhoCoV_limb2'};
end
