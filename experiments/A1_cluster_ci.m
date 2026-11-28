function [out, metrics] = A1_cluster_ci(cfg, R)
%A1_CLUSTER_CI  Cluster-bootstrap CIs of the published prior coverages (review M1).
%   The paper judged coverage against a binomial band 0.95 +- 1.96*sqrt(.95*.05/n)
%   with n = n_prior * n_prior_rep test cases. The n_prior_rep noise
%   realisations of one test geometry share its model error, so the cases
%   are clustered. A1 resamples the test geometries (clusters) with
%   replacement and reports the 95% percentile CI of the coverage, plus
%   the design effect deff = var_cluster / var_binomial.
%   Inputs (no new simulation):
%     E1_results.mat : CPdrawS (shift) and CPdraw (mod), n_prior x nk x ni
%     E2_results.mat : Hn / Hm / Hs (cases x variants x quantities), saved
%                      by E2_sim_costa from the 2026-11-23 revision on; older
%                      E2 runs lack them and are skipped with a warning.
%   cfg.a1.e1_dirs / e2_dirs : run folders; cfg.a1.keep : regexp on method
%   names kept from each folder (same order), so that every reconstructor
%   is taken from the run used in the paper.
%   E2 rows: every CL / OD step and Pcross, plus CL_mean / OD_mean (per-draw
%   coverage averaged over the PEEP steps, as in Table 2).
%   Outputs: A1_E1_cluster_ci.csv, A1_E2_cluster_ci.csv.
%
%   Author: Hoang Nhut Huynh

A = cfg.a1;
rs = RandStream('mt19937ar', 'Seed', A.boot_seed);
rows = {};
for d = 1:numel(A.e1_dirs)
    S = load(fullfile(A.e1_dirs{d}, 'E1_results.mat'));
    np = size(S.CPdrawS, 1); nrep = A.e1_rep;
    bidx = randi(rs, np, [np, A.n_boot]);
    for k = 1:numel(S.methods)
        if isempty(regexp(S.methods{k}, A.keep{d}, 'once')), continue; end
        for i = 1:numel(S.names)
            for v = 1:2
                if v == 1, pd = S.CPdrawS(:, k, i); lab = 'shift';
                else,      pd = S.CPdraw(:, k, i);  lab = 'mod'; end
                rows{end+1} = summarise('E1', S.methods{k}, S.names{i}, lab, pd, nrep, bidx); %#ok<AGROW>
            end
        end
    end
end
T1 = struct2table([rows{:}]);
writetable(T1, fullfile(R.dir, 'A1_E1_cluster_ci.csv'));
disp(T1);

rows = {};
for d = 1:numel(A.e2_dirs)
    S = load(fullfile(A.e2_dirs{d}, 'E2_results.mat'));
    if ~isfield(S, 'Hs')
        warning('IdxUQ:A1', 'A1: %s has no per-case hits (rerun E2 after the revision).', A.e2_dirs{d});
        continue
    end
    nrep = S.n_prior_rep; np = size(S.Hs, 1) / nrep;
    bidx = randi(rs, np, [np, A.n_boot]);
    qn = S.qnames;
    for v = 1:numel(S.variants)
        mk = S.methods{S.vk(v)};
        if isempty(regexp(mk, A.keep{d}, 'once')), continue; end
        PD = nan(np, numel(qn));
        for j = 1:numel(qn)
            pd = mean(reshape(S.Hs(:, v, j), nrep, np), 1, 'omitnan')';
            PD(:, j) = pd;
            rows{end+1} = summarise('E2', S.variants{v}, qn{j}, 'shift', pd, nrep, bidx); %#ok<AGROW>
        end
        % mean over PEEP steps per test draw (the CL / OD value of Table 2)
        for pre = {'CL@', 'OD@'}
            jj = strncmp(qn, pre{1}, 3);
            pd = mean(PD(:, jj), 2, 'omitnan');
            rows{end+1} = summarise('E2', S.variants{v}, [pre{1}(1:2) '_mean'], 'shift', pd, nrep, bidx); %#ok<AGROW>
        end
    end
end
if ~isempty(rows)
    T2 = struct2table([rows{:}]);
    writetable(T2, fullfile(R.dir, 'A1_E2_cluster_ci.csv'));
    disp(T2);
else
    T2 = table();
end
out = struct('T1', T1, 'T2', T2);
save(fullfile(R.dir, 'A1_results.mat'), '-struct', 'out');
sel = strcmp(T1.interval, 'shift');
metrics.primary_name  = 'median_deff_E1_shift';
metrics.primary_value = median(T1.deff(sel), 'omitnan');
metrics.n_shift_ci_excludes_095 = nnz(sel & (T1.ci_hi < 0.95 | T1.ci_lo > 0.95));
end

% =========================================================================
function r = summarise(src, method, index, lab, pd, nrep, bidx)
c  = mean(pd, 'omitnan');
B  = size(bidx, 2); cb = nan(B, 1);
for b = 1:B, cb(b) = mean(pd(bidx(:, b)), 'omitnan'); end
n  = numel(pd) * nrep;
vb = c * (1 - c) / n;                         % binomial variance, independent cases
r = struct('source', src, 'method', method, 'index', index, 'interval', lab, ...
    'coverage', c, 'ci_lo', idx_quantile(cb, 0.025), 'ci_hi', idx_quantile(cb, 0.975), ...
    'binom_halfwidth', 1.96 * sqrt(0.95 * 0.05 / n), ...
    'deff', var(cb, 'omitnan') / max(vb, eps), 'n_draws', numel(pd), 'n_rep', nrep);
end
