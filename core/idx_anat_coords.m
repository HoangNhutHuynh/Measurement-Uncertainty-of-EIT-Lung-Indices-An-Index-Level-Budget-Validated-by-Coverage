function [u, v] = idx_anat_coords(xn, yn, cfg)
%IDX_ANAT_COORDS  Normalised image coordinates -> anatomical coordinates.
%   u : lateral, 0 = patient right, 1 = patient left
%   v : ventral-dorsal, 0 = ventral, 1 = dorsal
%   Orientation flags live in cfg.model (check them once with show_fem /
%   the inspect figures before trusting CoV or RL on real data).
%
%   Author: Hoang Nhut Huynh

if cfg.model.right_is_xmin, u = xn; else, u = 1 - xn; end
if cfg.model.ventral_is_ymax, v = 1 - yn; else, v = yn; end
end
