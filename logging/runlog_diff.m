function ch = runlog_diff(Fa, Fb)
%RUNLOG_DIFF  Keys whose value differs between two flattened configs.
%   ch = {key, old, new; ...}. run.tag and run.hypothesis are ignored.
%
%   Author: Hoang Nhut Huynh

skip = {'run.tag', 'run.hypothesis'};
ka = Fa(:, 1); kb = Fb(:, 1);
keys = union(ka, kb, 'stable');
ch = cell(0, 3);
for i = 1:numel(keys)
    if any(strcmp(keys{i}, skip)), continue; end
    ia = find(strcmp(ka, keys{i}), 1);
    ib = find(strcmp(kb, keys{i}), 1);
    a = '<absent>'; b = '<absent>';
    if ~isempty(ia), a = Fa{ia, 2}; end
    if ~isempty(ib), b = Fb{ib, 2}; end
    if ~strcmp(a, b), ch(end+1, :) = {keys{i}, a, b}; end %#ok<AGROW>
end
end
