function idx_show(vec, ops, ax, ttl)
%IDX_SHOW  Show an inside-pixel vector as an image (NaN outside the thorax).
%   Author: Hoang Nhut Huynh
n  = ops.grid.npix;
im = nan(n * n, 1);
im(ops.inside) = vec;
im = reshape(im, n, n);
h  = imagesc(ax, ops.grid.gx, ops.grid.gy, im);
set(h, 'AlphaData', ~isnan(im));
axis(ax, 'xy'); axis(ax, 'image');
colorbar(ax);
title(ax, ttl, 'Interpreter', 'none');
end
