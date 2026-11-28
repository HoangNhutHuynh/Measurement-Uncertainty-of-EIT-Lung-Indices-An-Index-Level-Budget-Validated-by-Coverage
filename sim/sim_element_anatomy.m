function [an, sig0] = sim_element_anatomy(fmdl, cfg, theta_deg)
%SIM_ELEMENT_ANATOMY  Anatomy and background conductivity on mesh elements.
%
%   Author: Hoang Nhut Huynh

S  = cfg.sim;
nd = fmdl.nodes(:, 1:2); el = fmdl.elems;
bb = [min(nd, [], 1); max(nd, [], 1)];
sz = bb(2, :) - bb(1, :);
ce = (nd(el(:,1), :) + nd(el(:,2), :) + nd(el(:,3), :)) / 3;
an = sim_anatomy((ce(:,1) - bb(1,1)) / sz(1), (ce(:,2) - bb(1,2)) / sz(2), sz, cfg, theta_deg);
sig0 = S.sigma_bg * ones(size(el, 1), 1);
sig0(an.lung)  = S.sigma_lung;
sig0(an.heart) = S.sigma_heart;
end
