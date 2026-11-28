function out = run_experiment(exp_fun, cfg)
%RUN_EXPERIMENT  Run one experiment with full logging.
%   out = run_experiment(@E1_sim_coverage, cfg)
%   1. creates runs/<experiment>/<yyyymmdd_HHMMSS>_<tag>/
%   2. saves the full config (config.mat, config.txt) and the console (console.txt)
%   3. runs  [out, metrics] = exp_fun(cfg, R)
%   4. appends an entry to runs/RUN_LOG.md (hypothesis, parameters changed
%      since the previous run of the same experiment, key metrics, a line
%      for your conclusion) and a row to runs/run_index.csv
%   A crash is logged as FAILED (with the error) and then re-thrown.
%
%   Author: Hoang Nhut Huynh

exp_name = func2str(exp_fun);
rng(cfg.seed, 'twister');
R = runlog_start(cfg, exp_name);
out = [];
try
    [out, metrics] = exp_fun(cfg, R);
    status = 'OK';
    if isfield(metrics, 'status'), status = metrics.status; end
    runlog_finish(R, cfg, metrics, status, '');
catch ME
    fprintf(2, '%s\n', getReport(ME, 'extended', 'hyperlinks', 'off'));
    runlog_finish(R, cfg, struct(), 'FAILED', ME.message);
    rethrow(ME);
end
end
