function tr = sim_truth(fmdl, cfg, ampA)
%SIM_TRUTH  True indices on the pixel grid of the data-generating mesh.
%   Uses the anatomy at theta = 0 (anatomical frame) and the linear proxy
%   delta Z = -delta sigma, consistent with cfg.recon.sign = -1.
%   ampA : mean tidal amplitude factor of segment A.
%
%   Author: Hoang Nhut Huynh

S  = cfg.sim;
G  = idx_grid_map(fmdl, cfg.grid.npix);
sz = G.bbox(2, :) - G.bbox(1, :);
at = sim_anatomy(G.xn(G.inside), G.yn(G.inside), sz, cfg, 0);
tv = S.sigma_lung * S.tidal * ampA * (at.w .* at.lung);

ops = struct('u', at.u, 'v', at.v, 'grid', G, 'inside', G.inside);
g = idx_from_tv(tv, ops, cfg);
g.dEELI_rel = sum(S.sigma_lung * S.eeli * (at.ue .* at.lung)) / g.TVglob;

tr.g = g; tr.tv = tv; tr.ops = ops; tr.anat = at;
end
