function runlog_finish(R, cfg, metrics, status, errmsg)
%RUNLOG_FINISH  Save metrics, append RUN_LOG.md and run_index.csv.
%
%   Author: Hoang Nhut Huynh

dur = toc(R.t0);
fprintf('=== %s finished: %s (%.1f s)\n', R.id, status, dur);
diary off

mflat = runlog_flatten(metrics);
save(fullfile(R.dir, 'metrics.mat'), 'metrics', 'mflat', 'status', 'errmsg', 'dur');

% parameters changed since the previous run of the same experiment
prev = runlog_previous(R);
changes = cell(0, 3);
if ~isempty(prev)
    P = load(fullfile(prev.dir, 'config.mat'), 'flat');
    changes = runlog_diff(P.flat, runlog_flatten(cfg));
end

hyp = cfg.run.hypothesis;
if isempty(hyp), hyp = '(none)'; end

fid = fopen(fullfile(R.root, 'RUN_LOG.md'), 'a');
fprintf(fid, '\n## %s | %s | %s\n', R.id, R.exp, status);
fprintf(fid, '- Started: %s | duration: %.1f s | seed: %d | tag: %s\n', ...
    R.started, dur, cfg.seed, cfg.run.tag);
fprintf(fid, '- Hypothesis: %s\n', hyp);
if isempty(prev)
    fprintf(fid, '- Changes vs previous run: (first run of this experiment)\n');
else
    fprintf(fid, '- Changes vs previous run (%s): %d\n', prev.id, size(changes, 1));
    for i = 1:size(changes, 1)
        fprintf(fid, '    - `%s`: %s -> %s\n', changes{i, :});
    end
end
if ~isempty(errmsg)
    fprintf(fid, '- Error: %s\n', errmsg);
end
fprintf(fid, '- Key metrics:\n');
for i = 1:min(size(mflat, 1), 250)
    fprintf(fid, '    - %s = %s\n', mflat{i, 1}, mflat{i, 2});
end
fprintf(fid, '- Folder: %s\n', R.dir);
fprintf(fid, '- Conclusion: _(fill in after looking at the figures)_\n');
fclose(fid);

f = fullfile(R.root, 'run_index.csv');
newf = exist(f, 'file') ~= 2;
fid = fopen(f, 'a');
if newf
    fprintf(fid, 'run_id,experiment,status,duration_s,tag,primary_metric,primary_value,n_changes,hypothesis\n');
end
pn = ''; pv = NaN;
if isfield(metrics, 'primary_name'), pn = metrics.primary_name; end
if isfield(metrics, 'primary_value') && isscalar(metrics.primary_value), pv = metrics.primary_value; end
fprintf(fid, '%s,%s,%s,%.1f,%s,%s,%.6g,%d,"%s"\n', R.id, R.exp, status, dur, ...
    cfg.run.tag, pn, pv, size(changes, 1), strrep(cfg.run.hypothesis, '"', ''''));
fclose(fid);
% every numeric metric in long format: one file for all runs and experiments,
% easy to filter / pivot (Excel, pandas) without opening any run folder
f = fullfile(R.root, 'metrics_long.csv');
newf = exist(f, 'file') ~= 2;
N = runlog_numflat(metrics);
fid = fopen(f, 'a');
if newf, fprintf(fid, 'run_id,experiment,tag,status,metric,value\n'); end
for i = 1:size(N, 1)
    fprintf(fid, '%s,%s,%s,%s,%s,%.8g\n', R.id, R.exp, cfg.run.tag, status, N{i, 1}, N{i, 2});
end
fclose(fid);
fprintf('Logged to %s (+ run_index.csv, metrics_long.csv)\n', fullfile(R.root, 'RUN_LOG.md'));
end

function prev = runlog_previous(R)
% most recent earlier run folder of the same experiment that has a config
prev = [];
d = dir(fullfile(R.root, R.exp));
names = {d([d.isdir]).name};
ok = cellfun(@(n) n(1) ~= '.' && exist(fullfile(R.root, R.exp, n, 'config.mat'), 'file') == 2, names);
names = sort([names(ok & ~strcmp(names, R.id)), {R.id}]);
k = find(strcmp(names, R.id), 1);
if k == 1, return; end
prev.id  = names{k - 1};
prev.dir = fullfile(R.root, R.exp, prev.id);
end
