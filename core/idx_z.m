function z = idx_z(level)
%IDX_Z  Two-sided normal quantile, e.g. idx_z(0.95) = 1.96 (no toolbox).
%   Author: Hoang Nhut Huynh
z = sqrt(2) * erfinv(level);
end
