function opsH = idx_harmonized_ops(ops, Gn, cfg)
%IDX_HARMONIZED_OPS  Backus-Gilbert-type reconstructor with a fixed target PSF.
%   opsH = idx_harmonized_ops(ops, Gn, cfg)
%   Solves  min_R ||R*J - T||_F^2 + beta*tr(R*Gn*R')  =>  R = T J' (J J' + beta Gn)^-1
%   T(:,e) is a Gaussian of width cfg.harm.sigma (normalised image units)
%   centred on element e and scaled to the element area, so every device /
%   electrode layout is driven towards the SAME point-spread function.
%   beta = cfg.harm.beta * trace(J J') / trace(Gn)  (dimensionless knob).
%
%   Author: Hoang Nhut Huynh

J = ops.J; fmdl = ops.fmdl; G = ops.grid;
nd = fmdl.nodes(:, 1:2); el = fmdl.elems;
sz = G.bbox(2, :) - G.bbox(1, :);
p1 = nd(el(:,1), :); p2 = nd(el(:,2), :); p3 = nd(el(:,3), :);
ce = ((p1 + p2 + p3) / 3 - G.bbox(1, :)) ./ sz;
a  = 0.5 * abs((p2(:,1)-p1(:,1)).*(p3(:,2)-p1(:,2)) - (p3(:,1)-p1(:,1)).*(p2(:,2)-p1(:,2)));
a  = a / (sz(1) * sz(2));                               % normalised element area
xi = G.xn(ops.inside); yi = G.yn(ops.inside);

D2 = (xi - ce(:, 1)').^2 + (yi - ce(:, 2)').^2;         % nIn x nE
T  = exp(-D2 / (2 * cfg.harm.sigma^2));
T  = T ./ max(sum(T, 1), eps) .* (a' / G.pix_area_n);   % image mass = element area

JJ   = J * J';
beta = cfg.harm.beta * trace(JJ) / trace(Gn);
Ah   = (T * J') / (JJ + beta * Gn);

opsH = ops;
opsH.A = ops.sign * Ah;
opsH.name = [ops.name '+harm'];
end
