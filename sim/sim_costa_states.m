function [tv, qt] = sim_costa_states(fmdl_f, ops, cfg, theta, peep)
%SIM_COSTA_STATES  Noise-free tidal images and true Costa values per PEEP.
%   [tv, qt] = sim_costa_states(fmdl_f, ops, cfg, theta, peep)
%   Same model as the E2 recording (sim_compliance, cfg.e2) but only the
%   end-expiratory and end-inspiratory state of each step are solved
%   (2 forward solves per step), which is all a noise-free Costa needs.
%   tv : nIn x K tidal images (ops.A * (v_ins - v_exp))
%   qt : [CL(1:K), OD(1:K), Pcross] of the exact curves on the fine grid
%
%   Author: Hoang Nhut Huynh

E = cfg.e2; S = cfg.sim; peep = peep(:)'; K = numel(peep);
[an, sig0] = sim_element_anatomy(fmdl_f, cfg, theta);
C_el = sim_compliance(an, peep, E) .* an.lung;
cs = E.tidal / max(C_el(:));
img = mk_image(fmdl_f, sig0);
tv = nan(size(ops.A, 1), K);
for j = 1:K
    base = sig0 - S.sigma_lung * E.aer_per_cmH2O * (peep(j) - min(peep)) * an.lung;
    img.elem_data = base;                              v0 = fwd_solve(img);
    img.elem_data = base - S.sigma_lung * cs * C_el(:, j); v1 = fwd_solve(img);
    tv(:, j) = ops.A * (v1.meas - v0.meas);
end
G  = idx_grid_map(fmdl_f, cfg.grid.npix);
sz = G.bbox(2, :) - G.bbox(1, :);
at = sim_anatomy(G.xn(G.inside), G.yn(G.inside), sz, cfg, theta);
Ct = sim_compliance(at, peep, E) .* at.lung;
[CLt, ODt, Xt] = idx_costa(Ct, peep, cfg.index.costa_roi_frac);
qt = [CLt, ODt, Xt];
end
