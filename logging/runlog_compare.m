function C = runlog_compare(exp_name, root)
%RUNLOG_COMPARE  Side-by-side table of all runs of one experiment.
%   C = runlog_compare('E1_sim_coverage')            % uses default runs folder
%   C = runlog_compare('E1_sim_coverage', cfg.run.root)
%   Columns: run id, status, every config key that differs between runs,
%   then every numeric metric. Written to runs/compare_<exp>.csv and the
%   short version (status, changed keys, primary metric) is printed.
%
%   Author: Hoang Nhut Huynh

if nargin < 2
    c = default_config();
    root = c.run.root;
end
base = fullfile(root, exp_name);
d = dir(base);
names = sort({d([d.isdir]).name});
names = names(~ismember(names, {'.', '..'}));

runs = {}; st = {}; MK = {}; MV = {}; CF = {};
for i = 1:numel(names)
    f = fullfile(base, names{i});
    if exist(fullfile(f, 'metrics.mat'), 'file') ~= 2, continue; end
    S = load(fullfile(f, 'metrics.mat'));
    K = load(fullfile(f, 'config.mat'), 'flat');
    N = runlog_numflat(S.metrics);
    runs{end+1} = names{i}; st{end+1} = S.status;  %#ok<AGROW>
    MK{end+1} = N(:, 1); MV{end+1} = N(:, 2); CF{end+1} = K.flat; %#ok<AGROW>
end
if isempty(runs), fprintf('No finished runs in %s\n', base); C = {}; return; end

% config keys that vary across runs
allk = vertcat(CF{:});
allk = unique(allk(:, 1), 'stable');
allk = setdiff(allk, {'run.hypothesis', 'run.root'}, 'stable');
vary = {};
for j = 1:numel(allk)
    vals = cellfun(@(F) lookup(F, allk{j}), CF, 'UniformOutput', false);
    if numel(unique(vals)) > 1, vary{end+1} = allk{j}; end %#ok<AGROW>
end
mk = unique(vertcat(MK{:}), 'stable');

nr = numel(runs);
C = cell(nr + 1, 2 + numel(vary) + numel(mk));
C(1, :) = [{'run_id', 'status'}, vary(:)', mk(:)'];
for i = 1:nr
    C{i+1, 1} = runs{i}; C{i+1, 2} = st{i};
    for j = 1:numel(vary), C{i+1, 2+j} = lookup(CF{i}, vary{j}); end
    for j = 1:numel(mk)
        k = find(strcmp(MK{i}, mk{j}), 1);
        if isempty(k), C{i+1, 2+numel(vary)+j} = NaN; else, C{i+1, 2+numel(vary)+j} = MV{i}{k}; end
    end
end
out = fullfile(root, ['compare_' exp_name '.csv']);
writecell(C, out);

short = [1, 2, 2 + (1:numel(vary)), 2 + numel(vary) + find(strcmp(mk, 'primary_value'))];
disp(C(:, short));
fprintf('Full table: %s\n', out);
end

function v = lookup(F, key)
k = find(strcmp(F(:, 1), key), 1);
if isempty(k), v = '<absent>'; else, v = F{k, 2}; end
end
