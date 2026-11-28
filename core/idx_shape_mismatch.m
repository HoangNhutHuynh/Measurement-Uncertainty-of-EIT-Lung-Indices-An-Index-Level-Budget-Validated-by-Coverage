function pct = idx_shape_mismatch(fa, fb, n)
%IDX_SHAPE_MISMATCH  Boundary mismatch between two 2-D meshes, 100*(1 - IoU).
%   Computed in physical coordinates on an n x n grid (default 200).
%   Note: Grychtol et al. 2012 may define shape mismatch differently;
%   report this as "1 - IoU" unless checked.
%
%   Author: Hoang Nhut Huynh

if nargin < 3, n = 200; end
na = fa.nodes(:, 1:2); nb = fb.nodes(:, 1:2);
lo = min([na; nb], [], 1); hi = max([na; nb], [], 1);
[X, Y] = meshgrid(linspace(lo(1), hi(1), n), linspace(lo(2), hi(2), n));
P  = [X(:) Y(:)];
ia = ~isnan(pointLocation(triangulation(double(fa.elems), na), P));
ib = ~isnan(pointLocation(triangulation(double(fb.elems), nb), P));
pct = 100 * (1 - nnz(ia & ib) / nnz(ia | ib));
end
