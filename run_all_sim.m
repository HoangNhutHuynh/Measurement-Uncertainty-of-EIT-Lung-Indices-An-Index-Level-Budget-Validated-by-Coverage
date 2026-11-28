%RUN_ALL_SIM  Simulation experiments, logged in runs/RUN_LOG.md.
%   Current batch: greit2d = E1 and E2 with a GREIT-type baseline
%   (GREIT2D@0.01/0.1/1, built in idx_make_ops) next to GN_noser@1.
%   Previous batch lam_real used {Laplace@0.3/1, NOSER@0.3/1, Tikhonov@1}.
%   Compare with runlog_compare('E1_sim_coverage') / ('E2_sim_costa').
%
%   Author: Hoang Nhut Huynh

setup_idxuq();   % EIDORS in <this folder>\eidors-v3.12-ng (see setup_idxuq)

smoke = false;   % true = tiny sizes, only to check the code runs

base = default_config();
% lambda grid moved to the range that works on real data (diag_real_recon:
% EIDORS hyperparameter 0.03 for NOSER on the pig mesh = lambda 0.79; at
% lambda 0.03 the real TV image is speckle). Runs up to costa_prior used
% {Laplace@0.01/0.03/0.1, NOSER@0.03, Tikhonov@0.03}.
base.recon.methods = {'GN_noser@1', 'GREIT2D@0.01', 'GREIT2D@0.1', 'GREIT2D@1'};
base.e1.n_outer = 40;
base.uq.n_mc    = 60;
base.e2.n_outer = 30;
if smoke, base = smoke_config(base); end

% ---- baseline: GREIT-type reconstructor (GREIT2D) vs NOSER@1 --------------
cfg = base;
cfg.run.tag = 'greit2d';
cfg.run.hypothesis = ['the bias-shifted interval also reaches ~0.95 prior coverage with a ' ...
                      'GREIT-type reconstructor; noise-only intervals fail as for GN'];
run_experiment(@E1_sim_coverage, cfg);

cfg = base;
cfg.run.tag = 'greit2d';
cfg.run.hypothesis = 'Costa with GREIT2D: shift interval ~0.95 as with GN NOSER@1';
run_experiment(@E2_sim_costa, cfg);

runlog_compare('E1_sim_coverage', base.run.root);
runlog_compare('E2_sim_costa', base.run.root);
