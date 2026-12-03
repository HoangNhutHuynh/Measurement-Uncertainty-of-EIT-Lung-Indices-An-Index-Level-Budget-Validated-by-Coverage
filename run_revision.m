%RUN_REVISION  Extra runs for the strict review of 2026-11-23 (paper/archive/review_strict_snaa_2026-11-23.md).
%   A1   cluster-bootstrap CIs of the published E1 coverages      (M1, no simulation, minutes)
%   E11  porcine ensembles: other contours, shape-prior centres,
%        fixed / random ventilation pattern                       (M7, C1, about 1 h)
%   E10  simulation: random ventilation pattern in ensemble and
%        test, value-dependent bias, within-subject coverage      (C1, M3, M1, several hours)
%   A2   porcine terms with the contour inside the prior, from the
%        saved E11 errors (follow-up of E11, no simulation, seconds)
%   E2   optional rerun (lam_real and greit2d settings) so that
%        the per-case Costa hits are saved for A1                 (M1 for CL/OD/Pcross)
%   Study map 2026-11-23 (flag only_study):
%   E12  real data, known change: null splits of stable plateaus
%        and pleural volume steps (study map C2, ~1-2 h, mostly the ensemble)
%   E10m E10 with test draws from a WIDER prior than the ensemble,
%        3 scenarios (study map C3; ensemble reused, test part only,
%        about the test time of E10 per scenario)
%   Follow-up 2026-11-24 (flag only_followup):
%   E2   rerun of the two published E2 runs (lam_real, greit2d) with the
%        same settings and seeds, so that the per-case Costa hits exist;
%        the coverages must reproduce the old E2_prior_coverage.csv
%        (checked and printed); then A1 again with the two new folders  (M1 for CL/OD/Pcross)
%   E12  rerun with min_breaths = 2 and skip_frac = 0, so that more short
%        Dargaville plateaus enter the null split                       (C2, ~10 min)
%   Panel review 2026-11-24 (flag only_baselines):
%   A3   external baselines (linear AEA, split conformal, empirical quantile)
%        against the paper intervals on the E10 test draws, within the
%        ensemble prior and for the 'mis_both' scenario     (risk 2, ~1-1.5 h each)
%   Review 2026-11-27 (flag only_m1):
%   E10  rerun of rev_pattern and the 3 wider-prior scenarios with
%        cfg.e10.case_seed (per-case streams; ensemble terms reused)
%   A3   rerun on the same per-case streams and bootstrap resamples, so
%        shiftP / modP / cal equal the E10 rows (checked and printed)  (M1)
%   A4   Monte Carlo convergence of s_n, n_mc = 60 against 1000       (M3, ~1 h)
%   Pre-submission review 2026-12-01 (flag only_p0):
%   E1   rerun of lam_real and greit2d with the dEELI_rel ensemble term on
%        the recording path (sim_eeli_rec); GI, CoV, RL rows must be
%        identical to the published runs (checked and printed)        (P0-02)
%   A1   cluster CIs on the two new E1 folders
%   E10  new ensemble (no ens_from) + 3 wider-prior scenarios, Eq. (5)
%        with (s_res/k)^2, per-case points saved                (P0-02, P1-05)
%   A3   on the new E10 terms, identical rows checked as before
%   E7, E12  real data with the corrected Eq. (5)                     (P1-05)
%   Results go to runs/<experiment>/<date>_<tag> and runs/RUN_LOG.md as usual.
%   Set smoke = true first to check that the code runs.
%
%   Author: Hoang Nhut Huynh

setup_idxuq();
smoke    = false;
rerun_e2 = false;
only_a2  = false;   % 2026-11-23: A1/E10/E11/A2 done
only_study = false; % 2026-11-24: E12 and E10 misprior done
only_followup = false;  % 2026-11-24: E2 rerun + A1 Costa, E12 n2 done
only_baselines = false; % 2026-11-25: A3 done
only_m1  = false;   % review 2026-11-27: E10 + A3 on shared case streams, A4 done
only_p0  = true;    % pre-submission review 2026-12-01: matched dEELI_rel term, Eq. (5)
run_p0   = struct('e1', true, 'e10', true, 'e10m', [true true true], 'a3', [true true], 'real', true);
run_m1   = struct('e10', true, 'e10m', [true true true], 'a3', [true true], 'a4', true);
run_a3 = [true true];   % in-prior test draws, 'mis_both' test draws
run_e2_ci = true;
run_e12_n2 = true;
run_e12  = true;
run_e10m = [true true true];   % mis_geom, mis_pattern, mis_both (cfg.e10m.scen)

base = default_config();
if smoke, base = smoke_config(base); end

if only_p0
    old = {'20261121_190300_lam_real', '20261122_125730_greit2d'};
    tags = {'rev_lam_real_rec', 'rev_greit2d_rec'};
    mth  = {{'GN_laplace@0.3', 'GN_laplace@1', 'GN_noser@0.3', 'GN_noser@1', 'GN_tikhonov@1'}, ...
            {'GN_noser@1', 'GREIT2D@0.01', 'GREIT2D@0.1', 'GREIT2D@1'}};
    if run_p0.e1
        new = cell(1, 2);
        for j = 1:2
            cfg = base; cfg.run.tag = tags{j};
            cfg.recon.methods = mth{j}; cfg.e1.n_outer = 40; cfg.uq.n_mc = 60;   % as published
            cfg.run.hypothesis = ['dEELI_rel ensemble on the recording path: shift interval at ' ...
                                  'nominal coverage; GI, CoV, RL identical to ' old{j}];
            run_experiment(@E1_sim_coverage, cfg);
            new{j} = newest_run(base.run.root, 'E1_sim_coverage', cfg.run.tag);
            if ~smoke
                check_e1(fullfile(base.run.root, 'E1_sim_coverage', old{j}), new{j});
            end
        end
        if ~smoke
            cfg = base; cfg.run.tag = 'rev_m1_rec'; cfg.a1.e1_dirs = new;
            cfg.a1.e2_dirs = {newest_run(base.run.root, 'E2_sim_costa', 'rev_lam_real'), ...
                              newest_run(base.run.root, 'E2_sim_costa', 'rev_greit2d')};
            cfg.run.hypothesis = 'cluster CIs of the E1 coverages with the matched dEELI_rel term';
            run_experiment(@A1_cluster_ci, cfg);
        end
    end
    if run_p0.e10
        cfg = base; cfg.run.tag = 'rev_pattern_rec'; cfg.e10.ens_from = '';
        cfg.run.hypothesis = 'new ensemble (dEELI_rel on the recording path), Eq. (5) with (s_res/k)^2';
        run_experiment(@E10_sim_pattern, cfg);
    end
    if any(run_p0.e10m) || any(run_p0.a3)
        ens = newest_run(base.run.root, 'E10_sim_pattern', 'rev_pattern_rec');
    end
    e10dir = struct('in', '', 'both', '');
    if ~smoke && (any(run_p0.e10m) || any(run_p0.a3)), e10dir.in = ens; end
    for j = find(run_p0.e10m)
        sc = base.e10m.scen(j);
        cfg = base; cfg.run.tag = ['rev_' sc.name '_rec'];
        cfg.e10.test_m_range = sc.test_m_range; cfg.e10.test_rot_range = sc.test_rot_range;
        cfg.e10.test_pattern = sc.test_pattern;
        if ~smoke, cfg.e10.ens_from = ens; end
        cfg.run.hypothesis = sprintf('%s with the matched dEELI_rel term', sc.name);
        run_experiment(@E10_sim_pattern, cfg);
        if j == 3, e10dir.both = newest_run(base.run.root, 'E10_sim_pattern', cfg.run.tag); end
    end
    tags = {'rev_baselines_rec', 'rev_baselines_misboth_rec'}; key = {'in', 'both'};
    for j = find(run_p0.a3)
        cfg = base; cfg.run.tag = tags{j};
        if smoke, cfg.a3.ens_from = ''; else, cfg.a3.ens_from = ens; end
        if j == 2
            sc = base.e10m.scen(3);
            cfg.e10.test_m_range = sc.test_m_range; cfg.e10.test_rot_range = sc.test_rot_range;
            cfg.e10.test_pattern = sc.test_pattern;
        end
        cfg.run.hypothesis = 'A3 on the new E10 terms: shiftP / modP / cal identical to E10';
        run_experiment(@A3_baselines, cfg);
        if ~isempty(e10dir.(key{j})) && ~smoke
            check_a3_e10(e10dir.(key{j}), newest_run(base.run.root, 'A3_baselines', tags{j}));
        end
    end
    if run_p0.real
        cfg = base; cfg.run.tag = 'shift_diff_eq5';
        cfg.run.hypothesis = 'Eq. (5) with (s_res/k)^2: CoV within-subject half-widths change by < 1%';
        run_experiment(@E7_real_shift, cfg);
        cfg = base; cfg.run.tag = 'rev_known_change_eq5';
        cfg.e12.min_breaths = 2; cfg.e12.skip_frac = 0;
        cfg.run.hypothesis = 'Eq. (5) with (s_res/k)^2: counts of excluded zero unchanged';
        run_experiment(@E12_real_known_change, cfg);
    end
    return
end

if only_m1
    ens = base.e10m.ens_from;                         % same ensemble terms as the published runs
    e10dir = struct();
    if run_m1.e10
        cfg = base; cfg.run.tag = 'rev_pattern_cs';
        if ~smoke, cfg.e10.ens_from = ens; end
        cfg.run.hypothesis = 'rev_pattern with per-case streams; coverages within the cluster CIs of the published run';
        run_experiment(@E10_sim_pattern, cfg);
        e10dir.in = newest_run(base.run.root, 'E10_sim_pattern', cfg.run.tag);
    end
    for j = find(run_m1.e10m)
        sc = base.e10m.scen(j);
        cfg = base; cfg.run.tag = ['rev_' sc.name '_cs'];
        cfg.e10.test_m_range = sc.test_m_range; cfg.e10.test_rot_range = sc.test_rot_range;
        cfg.e10.test_pattern = sc.test_pattern;
        if ~smoke, cfg.e10.ens_from = ens; end
        cfg.run.hypothesis = sprintf('%s with per-case streams', sc.name);
        run_experiment(@E10_sim_pattern, cfg);
        if j == 3, e10dir.both = newest_run(base.run.root, 'E10_sim_pattern', cfg.run.tag); end
    end
    tags = {'rev_baselines_cs', 'rev_baselines_misboth_cs'}; key = {'in', 'both'};
    for j = find(run_m1.a3)
        cfg = base; cfg.run.tag = tags{j};
        if smoke, cfg.a3.ens_from = ''; end
        if j == 2
            sc = base.e10m.scen(3);
            cfg.e10.test_m_range = sc.test_m_range; cfg.e10.test_rot_range = sc.test_rot_range;
            cfg.e10.test_pattern = sc.test_pattern;
        end
        cfg.run.hypothesis = 'A3 on the E10 case streams: shiftP / modP / cal identical to E10';
        run_experiment(@A3_baselines, cfg);
        if isfield(e10dir, key{j}) && ~smoke
            check_a3_e10(e10dir.(key{j}), newest_run(base.run.root, 'A3_baselines', tags{j}));
        end
    end
    if run_m1.a4
        cfg = base; cfg.run.tag = 'rev_nmc';
        cfg.run.hypothesis = 's_n with n_mc = 60 within about 10% of n_mc = 1000; noise coverage unchanged';
        run_experiment(@A4_nmc_check, cfg);
    end
    return
end

if only_baselines
    tags = {'rev_baselines', 'rev_baselines_misboth'};
    for j = find(run_a3)
        cfg = base; cfg.run.tag = tags{j};
        if j == 2
            sc = base.e10m.scen(3);                       % mis_both
            cfg.e10.test_m_range   = sc.test_m_range;
            cfg.e10.test_rot_range = sc.test_rot_range;
            cfg.e10.test_pattern   = sc.test_pattern;
        end
        cfg.run.hypothesis = ['linear AEA undercovers CoV/GI (misses the resolution and threshold ' ...
            'terms); conformal and quantile reach ~0.95 in the prior with widths like shiftP; ' ...
            'under the wider prior all absolute intervals lose coverage'];
        run_experiment(@A3_baselines, cfg);
    end
    return
end

if only_followup
    if run_e2_ci
        old = {'20261121_193349_lam_real', '20261122_132315_greit2d'};
        tags = {'rev_lam_real', 'rev_greit2d'};
        mth  = {{'GN_laplace@0.3', 'GN_laplace@1', 'GN_noser@0.3', 'GN_noser@1', 'GN_tikhonov@1'}, ...
                {'GN_noser@1', 'GREIT2D@0.01', 'GREIT2D@0.1', 'GREIT2D@1'}};
        new = cell(1, 2);
        for j = 1:2
            cfg = base; cfg.run.tag = tags{j};
            cfg.recon.methods = mth{j};
            cfg.e2.n_outer = 30; cfg.uq.n_mc = 60;     % as in the published runs
            cfg.run.hypothesis = sprintf('rerun of %s with per-case hits saved (for A1); coverages unchanged', old{j});
            run_experiment(@E2_sim_costa, cfg);
            new{j} = newest_run(base.run.root, 'E2_sim_costa', tags{j});
            if ~smoke
                check_same(fullfile(base.run.root, 'E2_sim_costa', old{j}, 'E2_prior_coverage.csv'), ...
                           fullfile(new{j}, 'E2_prior_coverage.csv'));
            end
        end
        cfg = base; cfg.run.tag = 'rev_m1_costa';
        cfg.a1.e2_dirs = new;
        cfg.run.hypothesis = 'cluster CIs of the E2 (Costa) shift coverages; E1 part repeats rev_m1';
        if ~smoke, run_experiment(@A1_cluster_ci, cfg); end
    end
    if run_e12_n2
        cfg = base; cfg.run.tag = 'rev_known_change_n2';
        cfg.e12.min_breaths = 2; cfg.e12.skip_frac = 0;
        cfg.run.hypothesis = ['null splits with short plateaus (>= 4 breaths): SD of z_noise > 1 ' ...
                              'on Dargaville as on the pleural recordings'];
        run_experiment(@E12_real_known_change, cfg);
    end
    return
end

if only_study
    if run_e12
        cfg = base; cfg.run.tag = 'rev_known_change';
        cfg.run.hypothesis = ['null splits of stable plateaus: the noise interval covers 0 in < 95% ' ...
                              'of halves splits (drift, breath variability), the breath-SD intervals ' ...
                              'near 95%; pleural air / fluid lowers RL and the change is detected'];
        run_experiment(@E12_real_known_change, cfg);
    end
    for j = find(run_e10m)
        sc = base.e10m.scen(j);
        cfg = base; cfg.run.tag = ['rev_' sc.name];
        cfg.e10.test_m_range   = sc.test_m_range;
        cfg.e10.test_rot_range = sc.test_rot_range;
        cfg.e10.test_pattern   = sc.test_pattern;
        if ~smoke, cfg.e10.ens_from = base.e10m.ens_from; end
        cfg.run.hypothesis = sprintf(['%s: test prior wider than the ensemble; shiftP / cal ' ...
            'coverage drops below 0.95 mainly for draws outside the ensemble prior'], sc.name);
        run_experiment(@E10_sim_pattern, cfg);
    end
    return
end

if only_a2
    cfg = base; cfg.run.tag = 'rev_pool';
    cfg.run.hypothesis = ['with the contour inside the prior the CoV bias of the pig data averages ' ...
                          'out and s_err grows; noise intervals cover the target in well under 95% ' ...
                          'of plausible geometries'];
    run_experiment(@A2_pooled_contour, cfg);
    return
end

cfg = base; cfg.run.tag = 'rev_m1';
cfg.run.hypothesis = ['clustered test cases: cluster CIs of the E1 shift coverage are wider than ' ...
                      'the binomial band (design effect > 1)'];
if ~smoke, run_experiment(@A1_cluster_ci, cfg); end

cfg = base; cfg.run.tag = 'rev_contour';
cfg.run.hypothesis = ['CoV b_mod on the pig data depends on the nominal contour and on the ' ...
                      'ventilation pattern; the share of excluded plateaus changes with it'];
run_experiment(@E11_real_contour, cfg);

cfg = base; cfg.run.tag = 'rev_pattern';
cfg.run.hypothesis = ['with an unknown pattern the fixed-pattern shift interval undercovers CoV; ' ...
                      'a pattern prior (shiftP) or a value-dependent bias (cal) restores ~0.95; ' ...
                      'the within-subject interval covers ~0.95'];
run_experiment(@E10_sim_pattern, cfg);

if rerun_e2
    cfg = base; cfg.run.tag = 'rev_lam_real';
    cfg.recon.methods = {'GN_laplace@0.3', 'GN_laplace@1', 'GN_noser@0.3', 'GN_noser@1', 'GN_tikhonov@1'};
    cfg.e2.n_outer = 30; cfg.uq.n_mc = 60;
    cfg.run.hypothesis = 'rerun of lam_real E2 with per-case hits saved (for A1)';
    run_experiment(@E2_sim_costa, cfg);
    cfg.run.tag = 'rev_greit2d';
    cfg.recon.methods = {'GN_noser@1', 'GREIT2D@0.01', 'GREIT2D@0.1', 'GREIT2D@1'};
    cfg.run.hypothesis = 'rerun of greit2d E2 with per-case hits saved (for A1)';
    run_experiment(@E2_sim_costa, cfg);
    % then point cfg.a1.e2_dirs to the two new folders and run A1 again
end

% =========================================================================
function d = newest_run(root, exp_name, tag)
%folder of the latest run of exp_name with this tag
L = dir(fullfile(root, exp_name, ['*_' tag]));
L = L([L.isdir]);
if isempty(L), error('IdxUQ:run', 'No run %s/*_%s found.', exp_name, tag); end
[~, i] = max([L.datenum]);
d = fullfile(L(i).folder, L(i).name);
end

function check_e1(d_old, d_new)
%only the dEELI_rel rows may differ from the published E1 run
A = readtable(fullfile(d_old, 'E1_prior_coverage.csv'));
B = readtable(fullfile(d_new, 'E1_prior_coverage.csv'));
assert(isequal(A.method, B.method) && isequal(A.index, B.index), 'E1 rerun: rows differ');
e = strcmp(A.index, 'dEELI_rel');
d = abs([A.cov_prior_shift - B.cov_prior_shift, A.cov_prior_noise - B.cov_prior_noise, A.hw_shift - B.hw_shift]);
fprintf('check_e1: max |old - new| for GI, CoV, RL = %.3g (must be 0)\n', max(max(d(~e, :))));
if max(max(d(~e, :))) > 1e-9, warning('IdxUQ:p0', 'E1 rerun changed GI/CoV/RL: random stream moved.'); end
disp(table(B.method(e), A.cov_prior_shift(e), B.cov_prior_shift(e), A.hw_shift(e), B.hw_shift(e), ...
    'VariableNames', {'method', 'shift_old', 'shift_new', 'hw_old', 'hw_new'}));
end

function check_a3_e10(d_e10, d_a3)
%A3 rows of the paper intervals must equal the E10 rows (same cases, same resamples)
A = readtable(fullfile(d_e10, 'E10_prior_coverage.csv'));
B = readtable(fullfile(d_a3, 'A3_coverage.csv'));
iv = {'shiftP', 'modP', 'cal'}; dmax = 0; n = 0;
for r = 1:height(B)
    if ~any(strcmp(B.interval{r}, iv)), continue; end
    j = find(strcmp(A.method, B.method{r}) & strcmp(A.index, B.index{r}) & strcmp(A.interval, B.interval{r}));
    if numel(j) ~= 1, continue; end
    d = abs([A.coverage(j) - B.coverage(r), A.ci_hi(j) - B.ci_hi(r)]);
    d(isnan(d)) = 0; dmax = max([dmax, d]); n = n + 1;
end
fprintf('check_a3_e10: %d rows compared, max |E10 - A3| (coverage, ci_hi) = %.3g\n', n, dmax);
if dmax > 1e-9, warning('IdxUQ:m1', 'A3 and E10 differ (%.3g): check case_seed and boot settings.', dmax); end
end

function check_same(f_old, f_new)
%max |difference| of the numeric columns of two coverage tables
A = readtable(f_old); B = readtable(f_new);
if height(A) ~= height(B)
    warning('IdxUQ:rerun', 'Rerun has %d rows, old run %d: %s', height(B), height(A), f_new); return
end
v = intersect(A.Properties.VariableNames, B.Properties.VariableNames, 'stable');
dmax = 0;
for k = 1:numel(v)
    a = A.(v{k}); b = B.(v{k});
    if isnumeric(a) && isnumeric(b)
        dd = abs(a - b); dd(isnan(a) & isnan(b)) = 0; dd(isnan(a) ~= isnan(b)) = Inf;
        dmax = max(dmax, max(dd(:)));
    end
end
fprintf('check_same: max |old - new| over numeric columns = %.3g  (%s)\n', dmax, f_new);
if dmax > 1e-9
    warning('IdxUQ:rerun', 'Rerun differs from the published run (%.3g): check the settings.', dmax);
end
end
