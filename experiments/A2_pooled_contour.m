function [out, metrics] = A2_pooled_contour(cfg, R)
%A2_POOLED_CONTOUR  Porcine model-error terms with the nominal contour as part of the prior.
%   E7 took b_mod and s_err from one contour (pig_23kg, shape prior centred
%   at m = 0, fixed ventilation pattern). E11 showed that the CoV bias
%   changes sign with the contour (-4.1 to +4.4 points). A2 treats the
%   contour (and optionally the centre of the shape prior) as uncertain:
%   the per-draw errors of the selected E11 variants are pooled with equal
%   weight, and the pooled mean and standard deviation replace b_mod and
%   s_err. No new simulation: inputs are E11_results.mat (per-draw errors,
%   columns GI, CoV, RL) and E7_real_intervals.csv (plateau points and
%   noise standard deviations).
%   For every pool (cfg.a2.pools) and index it reports
%     b_mod, s_err                      pooled terms
%     excl_share                        plateaus with |b_mod| > z*s_n (as in the paper)
%     noise_cov_expected                mean over plateaus of the share of pooled
%                                       draws with |err| <= z*s_n, i.e. how often
%                                       the noise interval would contain the
%                                       target over the plausible geometries
%     median_hw_noise, median_hw_shift  z*s_n and z*sqrt(s_n^2 + s_err^2)
%   per recording and over all plateaus, plus per-plateau shift intervals.
%   Outputs: A2_pooled_terms.csv, A2_real_summary.csv, A2_real_intervals.csv.
%
%   Author: Hoang Nhut Huynh

A = cfg.a2;
z = idx_z(cfg.uq.level);
S = load(fullfile(A.e11_dir, 'E11_results.mat'));
V = S.variants;
qn = {'GI', 'CoV', 'RL'};

Ti = readtable(fullfile(A.e7_dir, 'E7_real_intervals.csv'), 'TextType', 'string');
Ti = Ti(Ti.dataset == string(A.dataset), :);
Ti.rec = extractBefore(Ti.unit, '_seg');

trow = {}; srow = {}; prow = {};
for p = 1:numel(A.pools)
    P = A.pools(p);
    keep = false(1, numel(V));
    for v = 1:numel(V)
        keep(v) = any(strcmp(V{v}.contour, P.contours)) && ...
                  any(abs(V{v}.m_offset - P.m_offset) < 1e-9) && ...
                  any(strcmp(V{v}.pattern, P.patterns));
    end
    if ~any(keep)
        warning('IdxUQ:A2', 'A2: pool %s matches no E11 variant, skipped.', P.name); continue
    end
    Err = cell2mat(cellfun(@(s) s.Err, V(keep), 'UniformOutput', false)');   % draws x 3
    fprintf('A2 pool %-10s: %d variants, %d draws\n', P.name, nnz(keep), size(Err, 1));
    for i = 1:numel(qn)
        e = Err(:, i); e = e(~isnan(e));
        b = mean(e); s = std(e);
        trow{end+1} = struct('pool', P.name, 'index', qn{i}, 'n_variants', nnz(keep), ...
            'n_draws', numel(e), 'b_mod', b, 's_err', s, ...
            'q025', idx_quantile(e, 0.025), 'q975', idx_quantile(e, 0.975)); %#ok<AGROW>
        Tq = Ti(Ti.index == string(qn{i}), :);
        recs = [unique(Tq.rec); "all"];
        for r = 1:numel(recs)
            if recs(r) == "all", m = true(height(Tq), 1); else, m = Tq.rec == recs(r); end
            sn = Tq.sd_noise(m);
            cov_n = arrayfun(@(x) mean(abs(e) <= z * x), sn);
            srow{end+1} = struct('pool', P.name, 'index', qn{i}, 'recording', char(recs(r)), ...
                'n_plateaus', nnz(m), 'excl_share', mean(abs(b) > z * sn), ...
                'noise_cov_expected', mean(cov_n), ...
                'median_hw_noise', median(z * sn), ...
                'median_hw_shift', median(z * sqrt(sn.^2 + s^2))); %#ok<AGROW>
        end
        for u = 1:height(Tq)
            hw = z * sqrt(Tq.sd_noise(u)^2 + s^2);
            prow{end+1} = struct('pool', P.name, 'index', qn{i}, 'unit', char(Tq.unit(u)), ...
                'point', Tq.point(u), 'corrected', Tq.point(u) - b, ...
                'shift_lo', Tq.point(u) - b - hw, 'shift_hi', Tq.point(u) - b + hw); %#ok<AGROW>
        end
    end
end
Tt = struct2table([trow{:}]); Ts = struct2table([srow{:}]); Tp = struct2table([prow{:}]);
writetable(Tt, fullfile(R.dir, 'A2_pooled_terms.csv'));
writetable(Ts, fullfile(R.dir, 'A2_real_summary.csv'));
writetable(Tp, fullfile(R.dir, 'A2_real_intervals.csv'));
disp(Tt); disp(Ts(strcmp(Ts.recording, 'all'), :));
out = struct('terms', Tt, 'summary', Ts);
save(fullfile(R.dir, 'A2_results.mat'), '-struct', 'out');

sel = strcmp(Ts.index, 'CoV') & strcmp(Ts.recording, 'all');
metrics.primary_name  = 'min_noise_cov_expected_CoV';
metrics.primary_value = min(Ts.noise_cov_expected(sel));
metrics.max_hw_shift_CoV = max(Ts.median_hw_shift(sel));
end
