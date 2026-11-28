function G = idx_grid_map(fmdl, npix, bbox)
%IDX_GRID_MAP  Map element values of a 2-D mesh onto an npix x npix grid.
%   G = idx_grid_map(fmdl, npix, bbox)
%   bbox : [xmin ymin; xmax ymax]; default = bounding box of fmdl.nodes.
%   G.P      sparse (npix^2 x nElem), pixel value = value of containing element
%   G.id     containing element of each pixel (NaN outside)
%   G.inside logical (npix^2 x 1)
%   G.xn,G.yn normalised pixel-centre coordinates in [0,1] (w.r.t. bbox)
%   G.gx,G.gy physical pixel-centre coordinates (for imagesc)
%
%   Author: Hoang Nhut Huynh

nd = fmdl.nodes(:, 1:2);
el = fmdl.elems;
if nargin < 3 || isempty(bbox)
    bbox = [min(nd, [], 1); max(nd, [], 1)];
end
xe = linspace(bbox(1,1), bbox(2,1), npix + 1);
ye = linspace(bbox(1,2), bbox(2,2), npix + 1);
xc = (xe(1:end-1) + xe(2:end)) / 2;
yc = (ye(1:end-1) + ye(2:end)) / 2;
[X, Y] = meshgrid(xc, yc);

TR = triangulation(double(el), nd);
id = pointLocation(TR, [X(:) Y(:)]);
in = ~isnan(id);
k  = find(in);

G.P      = sparse(k, id(in), 1, npix^2, size(el, 1));
G.id     = id;
G.inside = in;
G.xn     = (X(:) - bbox(1,1)) / (bbox(2,1) - bbox(1,1));
G.yn     = (Y(:) - bbox(1,2)) / (bbox(2,2) - bbox(1,2));
G.gx     = xc;
G.gy     = yc;
G.npix   = npix;
G.bbox   = bbox;
G.pix_area_n = 1 / npix^2;     % pixel area in normalised units
end
