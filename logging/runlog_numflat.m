function N = runlog_numflat(s, prefix)
%RUNLOG_NUMFLAT  Numeric leaves of a struct -> {key, value}; vectors expanded.
%
%   Author: Hoang Nhut Huynh

if nargin < 2, prefix = ''; end
N = cell(0, 2);
if isstruct(s) && isscalar(s)
    fn = fieldnames(s);
    for i = 1:numel(fn)
        if isempty(prefix), k = fn{i}; else, k = [prefix '.' fn{i}]; end
        N = [N; runlog_numflat(s.(fn{i}), k)]; %#ok<AGROW>
    end
elseif (isnumeric(s) || islogical(s)) && ~isempty(s) && numel(s) <= 64
    if isscalar(s)
        N = {prefix, double(s)};
    else
        for j = 1:numel(s)
            N(end+1, :) = {sprintf('%s_%d', prefix, j), double(s(j))}; %#ok<AGROW>
        end
    end
end
end
