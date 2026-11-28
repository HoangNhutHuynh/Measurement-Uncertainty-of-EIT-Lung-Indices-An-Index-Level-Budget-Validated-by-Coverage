function R = runlog_start(cfg, exp_name)
%RUNLOG_START  Create the run folder, save the config, start the diary.
%
%   Author: Hoang Nhut Huynh

if ~exist(cfg.run.root, 'dir'), mkdir(cfg.run.root); end
stamp = datestr(now, 'yyyymmdd_HHMMSS');
tag   = regexprep(cfg.run.tag, '[^\w\-]', '_');
R.id  = [stamp '_' tag];
R.exp = exp_name;
R.root = cfg.run.root;
R.dir = fullfile(cfg.run.root, exp_name, R.id);
mkdir(R.dir);
R.started = datestr(now, 'yyyy-mm-dd HH:MM:SS');
R.t0 = tic;
R.save_figs = cfg.run.save_figs;

flat = runlog_flatten(cfg);
save(fullfile(R.dir, 'config.mat'), 'cfg', 'flat');
fid = fopen(fullfile(R.dir, 'config.txt'), 'w');
for i = 1:size(flat, 1)
    fprintf(fid, '%s = %s\n', flat{i, 1}, flat{i, 2});
end
fclose(fid);

diary(fullfile(R.dir, 'console.txt'));
diary on
fprintf('=== %s | %s | started %s\n', exp_name, R.id, R.started);
fprintf('MATLAB %s\n', version);
try
    fprintf('EIDORS %s\n', eidors_obj('eidors_version'));
catch
end
if ~isempty(cfg.run.hypothesis)
    fprintf('Hypothesis: %s\n', cfg.run.hypothesis);
end
end
