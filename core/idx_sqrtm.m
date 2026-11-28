function L = idx_sqrtm(C)
%IDX_SQRTM  L with L*L' = C for a symmetric PSD matrix (eigen-decomposition,
%   robust when C is rank deficient).
%   Author: Hoang Nhut Huynh
[V, E] = eig((C + C') / 2);
L = V * diag(sqrt(max(diag(E), 0)));
end
