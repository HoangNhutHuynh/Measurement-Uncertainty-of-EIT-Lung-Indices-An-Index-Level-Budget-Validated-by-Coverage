function F = runlog_flatten(s, prefix)
%RUNLOG_FLATTEN  Nested struct -> {key, value-as-text} list.
%
%   Author: Hoang Nhut Huynh

if nargin < 2, prefix = ''; end
F = cell(0, 2);
if ~isstruct(s)
    F = {prefix, val2str(s)};
    return
end
if isempty(s)
    F = {prefix, '<empty struct>'};
    return
end
if numel(s) > 1
    for j = 1:numel(s)
        F = [F; runlog_flatten(s(j), sprintf('%s(%d)', prefix, j))]; %#ok<AGROW>
    end
    return
end
fn = fieldnames(s);
for i = 1:numel(fn)
    if isempty(prefix), k = fn{i}; else, k = [prefix '.' fn{i}]; end
    v = s.(fn{i});
    if isstruct(v)
        F = [F; runlog_flatten(v, k)]; %#ok<AGROW>
    else
        F(end+1, :) = {k, val2str(v)}; %#ok<AGROW>
    end
end
end

function t = val2str(v)
if ischar(v)
    t = v;
elseif isstring(v)
    t = char(strjoin(v, ','));
elseif isa(v, 'function_handle')
    t = func2str(v);
elseif isnumeric(v) || islogical(v)
    if numel(v) <= 24
        t = mat2str(double(v), 6);
    else
        t = sprintf('<%s %s, mean %.4g>', mat2str(size(v)), class(v), mean(double(v(:)), 'omitnan'));
    end
elseif iscell(v)
    parts = cellfun(@val2str, v, 'UniformOutput', false);
    t = ['{' strjoin(parts(:)', ', ') '}'];
else
    t = sprintf('<%s>', class(v));
end
end
