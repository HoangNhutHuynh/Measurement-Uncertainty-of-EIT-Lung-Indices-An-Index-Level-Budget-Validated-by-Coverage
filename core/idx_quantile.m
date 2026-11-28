function q = idx_quantile(x, p)
%IDX_QUANTILE  Linear-interpolation quantile of a vector, NaN ignored
%   (replacement for quantile/prctile, which need the Statistics Toolbox).
%   Author: Hoang Nhut Huynh
x = sort(x(~isnan(x(:))));
n = numel(x);
if n == 0, q = nan(size(p)); return; end
pos = 1 + (n - 1) * p(:);
lo = floor(pos); hi = ceil(pos); w = pos - lo;
q = reshape((1 - w) .* x(lo) + w .* x(hi), size(p));
end
