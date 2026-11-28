function [out, metrics] = E4_real_pleural_dose(cfg, R)
%E4_REAL_PLEURAL_DOSE  Dose-response 0-300 ml with intervals (gh_pleural_cavity).
%   For every series (air in / air out / fluid in) and volume:
%     yG, yR, yL = change of global / right / left EELI relative to 0 ml,
%                  in units of the global tidal variation at 0 ml
%     slopeG, R2G, rhoG (Spearman) of yG vs volume
%     LR = yR / (|yR| + |yL|)          (side index, > 0.5 = right-sided)
%     rev = yG(air_in) - yG(air_out)    (reversibility, at common volumes)
%   Two intervals for every quantity:
%     boot  - moving-block bootstrap over breaths (noise + physiology)
%     noise - SD from the measurement-noise model only
%   Expected physiology (not a result): air raises impedance (yR > 0, LR >
%   0.5), fluid lowers it. Original numbers of Hahn 2006 were not retrieved.
%
%   Author: Hoang Nhut Huynh

E = cfg.e4; reg = data_registry(); ent = reg.(E.dataset);
[ops, cfgd] = idx_real_setup(ent, cfg, E.method);
Vr = idx_load_frames(ent.ref_file, ent, ops.M);
vh = mean(Vr, 2);

ns = numel(ent.series);
F = cell(1, ns);
for s = 1:ns
    nf = numel(ent.series(s).files);
    F{s} = cell(1, nf);
    for f = 1:nf
        V = idx_load_frames(ent.series(s).files{f}, ent, ops.M);
        D = V - vh;
        T = idx_breath_table(D, ops, cfgd, ent.fs);
        F{s}{f} = struct('dI', D(:, T.ins), 'dE', D(:, T.exp), 'T', T, ...
            'L', idx_sqrtm(idx_noise_cov(D, '2nd_diff', cfg.uq.shrink)));
    end
end

% ---- ROI and sides from the 0 ml file of the first series ---------------
f0  = find(ent.series(1).volumes == 0, 1);
F0  = F{1}{f0};
tv0 = ops.A * mean(F0.dI - F0.dE, 2);
[~, aux0] = idx_from_tv(tv0, ops, cfgd);
roi = aux0.roi;
right = roi & ops.u < 0.5;
left  = roi & ops.u >= 0.5;
chk0 = idx_inspect_save(R, F0.T, tv0, ops, cfgd, 'E4_0ml', '0 ml reference (ROI source)', ent.fs);

aT = sum(ops.A, 1); aR = sum(ops.A(right, :), 1); aL = sum(ops.A(left, :), 1);
PB = cell(1, ns); NZ = cell(1, ns);
for s = 1:ns
    PB{s} = cell(1, numel(F{s})); NZ{s} = PB{s};
    for f = 1:numel(F{s})
        x = F{s}{f};
        PB{s}{f} = struct('eG', aT * x.dE, 'eR', aR * x.dE, 'eL', aL * x.dE, ...
                          'tvG', aT * (x.dI - x.dE));
        NZ{s}{f} = struct('nT', aT * x.L, 'nR', aR * x.L, 'nL', aL * x.L);
    end
end

[val, names] = dose_stats(PB, ent, E.pair);
nv = numel(val);

Vb = nan(E.n_boot, nv);
for b = 1:E.n_boot
    PBb = PB;
    for s = 1:ns
        for f = 1:numel(PB{s})
            p = PB{s}{f};
            ix = idx_block_boot(numel(p.eG), E.block_len);
            PBb{s}{f} = struct('eG', p.eG(ix), 'eR', p.eR(ix), 'eL', p.eL(ix), 'tvG', p.tvG(ix));
        end
    end
    Vb(b, :) = dose_stats(PBb, ent, E.pair);
end

Vn = nan(cfg.uq.n_mc, nv);
for m = 1:cfg.uq.n_mc
    PBn = PB;
    for s = 1:ns
        for f = 1:numel(PB{s})
            p = PB{s}{f}; n = NZ{s}{f}; B = numel(p.eG); M = size(n.nT, 2);
            ze = randn(M, B); zi = randn(M, B);
            PBn{s}{f} = struct('eG', p.eG + n.nT * ze, 'eR', p.eR + n.nR * ze, ...
                'eL', p.eL + n.nL * ze, 'tvG', p.tvG + n.nT * (zi - ze));
        end
    end
    Vn(m, :) = dose_stats(PBn, ent, E.pair);
end

a = (1 - cfg.uq.level) / 2;
lo = nan(1, nv); hi = lo;
for j = 1:nv
    q = idx_quantile(Vb(:, j), [a 1 - a]);
    lo(j) = q(1); hi(j) = q(2);
end
noise_sd = std(Vn, 0, 1, 'omitnan');
Tout = table(names(:), val(:), lo(:), hi(:), noise_sd(:), ...
    'VariableNames', {'quantity', 'point', 'boot_lo', 'boot_hi', 'noise_sd'});
writetable(Tout, fullfile(R.dir, 'E4_dose_response.csv'));
disp(Tout);

% ---- figure --------------------------------------------------------------
col = @(nm) find(strcmp(names, nm), 1);
if cfg.run.save_figs
    fh = idx_fig(cfg, 'Position', [50 50 380*ns 360]);
    for s = 1:ns
        subplot(1, ns, s); hold on;
        vols = ent.series(s).volumes; nm = ent.series(s).name;
        tags = {'yG', 'yR', 'yL'}; mk = {'ko-', 'rs-', 'b^-'};
        for t = 1:3
            j = arrayfun(@(v) col(sprintf('%s.%s@%g', nm, tags{t}, v)), vols);
            errorbar(vols, val(j), val(j) - lo(j), hi(j) - val(j), mk{t});
        end
        yline(0, 'k:'); xlabel('volume (ml)'); ylabel('\DeltaEELI / TV_{0 ml}');
        title(sprintf('%s: slope %.3g [%.3g, %.3g] /ml', nm, val(col([nm '.slopeG'])), ...
            lo(col([nm '.slopeG'])), hi(col([nm '.slopeG']))), 'Interpreter', 'none');
        legend({'global', 'right', 'left'}, 'Location', 'best');
    end
    runlog_savefig(R, fh, 'E4_dose_response');
end

out = struct('table', Tout, 'boot', Vb, 'noise', Vn, 'names', {names});
save(fullfile(R.dir, 'E4_results.mat'), '-struct', 'out');

for s = 1:ns
    nm = ent.series(s).name; f = matlab.lang.makeValidName(nm);
    j = col([nm '.slopeG']);
    metrics.(f).slopeG = [val(j) lo(j) hi(j)];
    j = col([nm '.R2G']);  metrics.(f).R2G  = [val(j) lo(j) hi(j)];
    j = col([nm '.rhoG']); metrics.(f).rhoG = [val(j) lo(j) hi(j)];
    vmax = max(ent.series(s).volumes);
    j = col(sprintf('%s.LR@%g', nm, vmax)); metrics.(f).LR_max = [val(j) lo(j) hi(j)];
end
metrics.check_0ml = chk0;
metrics.n_roi_right_left = [nnz(right) nnz(left)];
metrics.primary_name  = [ent.series(1).name '.slopeG'];
metrics.primary_value = val(col([ent.series(1).name '.slopeG']));
end

% =========================================================================
function [val, names] = dose_stats(PB, ent, pair)
val = []; names = {}; Y = cell(1, numel(PB));
for s = 1:numel(PB)
    vols = ent.series(s).volumes(:)'; nm = ent.series(s).name;
    f0 = find(vols == 0, 1);
    eG = cellfun(@(p) mean(p.eG), PB{s});
    eR = cellfun(@(p) mean(p.eR), PB{s});
    eL = cellfun(@(p) mean(p.eL), PB{s});
    tv0 = mean(PB{s}{f0}.tvG);
    yG = (eG - eG(f0)) / tv0; yR = (eR - eR(f0)) / tv0; yL = (eL - eL(f0)) / tv0;
    c  = polyfit(vols, yG, 1);
    R2 = 1 - sum((yG - polyval(c, vols)).^2) / sum((yG - mean(yG)).^2);
    rho = idx_spearman(vols, yG);
    LR = yR ./ (abs(yR) + abs(yL)); LR(f0) = NaN;
    lbl = @(t) arrayfun(@(v) sprintf('%s.%s@%g', nm, t, v), vols, 'UniformOutput', false);
    val   = [val, yG, yR, yL, c(1), R2, rho, LR]; %#ok<AGROW>
    names = [names, lbl('yG'), lbl('yR'), lbl('yL'), ...
             {[nm '.slopeG'], [nm '.R2G'], [nm '.rhoG']}, lbl('LR')]; %#ok<AGROW>
    Y{s} = yG;
end
if numel(pair) == 2
    i1 = find(strcmp({ent.series.name}, pair{1}), 1);
    i2 = find(strcmp({ent.series.name}, pair{2}), 1);
    if ~isempty(i1) && ~isempty(i2)
        [cv, ia, ib] = intersect(ent.series(i1).volumes, ent.series(i2).volumes);
        val = [val, Y{i1}(ia) - Y{i2}(ib)];
        names = [names, arrayfun(@(v) sprintf('rev_%s-%s@%g', pair{1}, pair{2}, v), ...
                                 cv, 'UniformOutput', false)];
    end
end
end
