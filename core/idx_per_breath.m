function Q = idx_per_breath(dI, dE, ops, cfg)
%IDX_PER_BREATH  [GI CoV RL TVglob] of every single breath (rows).
%   dI, dE : M x B data at end-inspiration / end-expiration
%
%   Author: Hoang Nhut Huynh

X = ops.A * (dI - dE);
B = size(X, 2);
Q = nan(B, 4);
for b = 1:B
    g = idx_from_tv(X(:, b), ops, cfg);
    Q(b, :) = [g.GI, g.CoV, g.RL, g.TVglob];
end
end
