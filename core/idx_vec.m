function x = idx_vec(g)
%IDX_VEC  Index struct -> row vector in the order of idx_names.
%   Author: Hoang Nhut Huynh
x = [g.GI, g.CoV, g.RL, g.dEELI_rel];
end
