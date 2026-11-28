function r = idx_spearman(x, y)
%IDX_SPEARMAN  Spearman rank correlation with tie handling (no toolbox).
%   Author: Hoang Nhut Huynh
x = x(:); y = y(:);
ok = ~isnan(x) & ~isnan(y);
x = x(ok); y = y(ok);
if numel(x) < 3, r = NaN; return; end
c = corrcoef(rank_ties(x), rank_ties(y));
r = c(1, 2);
end

function r = rank_ties(x)
[s, i] = sort(x);
n = numel(x); r = zeros(n, 1); k = 1;
while k <= n
    j = k;
    while j < n && s(j+1) == s(k), j = j + 1; end
    r(i(k:j)) = (k + j) / 2;
    k = j + 1;
end
end
