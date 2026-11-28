function RS = idx_resolution_maps(ops)
%IDX_RESOLUTION_MAPS  Point-spread-function maps of a linear reconstructor.
%   RS = idx_resolution_maps(ops)
%   Column e of the resolution operator ops.A * ops.J is the image of a unit
%   conductivity change in element e. From its half-maximum region:
%     PE  = distance between half-max centroid and element centroid
%     RES = radius of the disc with the half-max area (GREIT-style)
%   Both in normalised image units (thorax bounding box = 1 x 1), returned
%   per element and per inside pixel (value of the containing element).
%
%   Author: Hoang Nhut Huynh

fmdl = ops.fmdl; G = ops.grid; J = ops.J;
nE = size(J, 2);
nd = fmdl.nodes(:, 1:2); el = fmdl.elems;
sz = G.bbox(2, :) - G.bbox(1, :);
ce = (nd(el(:,1), :) + nd(el(:,2), :) + nd(el(:,3), :)) / 3;
ce = (ce - G.bbox(1, :)) ./ sz;
xi = G.xn(ops.inside); yi = G.yn(ops.inside);

PSF = ops.sign * (ops.A * J);            % nIn x nE, positive for +delta sigma
pe = nan(nE, 1); rr = nan(nE, 1);
for e = 1:nE
    p = PSF(:, e);
    m = max(p);
    if ~(m > 0), continue; end
    hm = p >= 0.5 * m;
    pe(e) = hypot(mean(xi(hm)) - ce(e, 1), mean(yi(hm)) - ce(e, 2));
    rr(e) = sqrt(nnz(hm) * G.pix_area_n / pi);
end
id = G.id(ops.inside);
RS.pe_elem  = pe;
RS.res_elem = rr;
RS.pe_pix   = pe(id);
RS.res_pix  = rr(id);
end
