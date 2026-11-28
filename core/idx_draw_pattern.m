function c = idx_draw_pattern(cfg, rs, P)
%IDX_DRAW_PATTERN  Random ventilation pattern and internal anatomy (one prior draw).
%   c = idx_draw_pattern(cfg, rs, P)
%   cfg : base configuration (its cfg.sim values are the centre of the prior)
%   rs  : RandStream (keeps pattern draws independent of geometry draws)
%   P   : prior (cfg.e10.pattern), fields
%         vd_grad    [lo hi]  ventral-dorsal gradient of tidal ventilation
%         left_factor[lo hi]  tidal weight of the left lung
%         patch_sd   [lo hi]  amplitude of the smooth patchiness
%         eeli_grad  [lo hi]  ventral-dorsal gradient of the EELI step
%         lung_c_jit  scalar  +- shift of the lung centres (normalised units)
%         lung_r_jit  scalar  +- relative change of the lung half-axes
%   Every draw also gets its own patchiness seed. The truth of a draw is
%   computed with the same c, so the target follows the drawn pattern.
%   Used by E10 (simulation) and E11 (porcine ensembles) to answer review
%   finding C1: the E1/E2/E7 ensembles kept the pattern fixed.
%
%   Author: Hoang Nhut Huynh

c = cfg;
u = @(r) r(1) + diff(r) * rand(rs);
c.sim.vd_grad     = u(P.vd_grad);
c.sim.left_factor = u(P.left_factor);
c.sim.patch_sd    = u(P.patch_sd);
c.sim.eeli_grad   = u(P.eeli_grad);
c.sim.patch_seed  = randi(rs, 2^31 - 1);
c.sim.anat.lung_c = cfg.sim.anat.lung_c + P.lung_c_jit * (2 * rand(rs, 1, 2) - 1);
c.sim.anat.lung_r = cfg.sim.anat.lung_r .* (1 + P.lung_r_jit * (2 * rand(rs, 1, 2) - 1));
end
