function idx = idx_block_boot(n, L)
%IDX_BLOCK_BOOT  Moving-block bootstrap resample of 1..n (block length L).
%   Breaths within a recording are serially correlated, so blocks of
%   consecutive breaths are resampled instead of single breaths.
%   Author: Hoang Nhut Huynh
L  = max(1, min(L, n));
nb = ceil(n / L);
st = randi(n - L + 1, nb, 1);
B  = (st + (0:L-1))';          % L x nb, one block per column
idx = B(:)';
idx = idx(1:n);
end
