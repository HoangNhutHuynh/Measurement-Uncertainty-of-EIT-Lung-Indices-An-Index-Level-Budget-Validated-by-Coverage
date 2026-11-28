function fmdl = idx_order_electrodes(fmdl, ent)
%IDX_ORDER_ELECTRODES  Renumber the electrodes of a 2-D model to match a device.
%   fmdl = idx_order_electrodes(fmdl, ent)
%   ng_mk_2d_model puts electrode 1 at the first boundary vertex of the
%   shape, which need not be where the device's electrode 1 sits. The
%   Goe-MF II datasets state: electrode 1 at the sternum (ventral midline),
%   numbered clockwise with #5 on the patient's right. This function
%   renumbers fmdl.electrode so that electrode 1 is the one closest to the
%   ventral midline and the numbers increase towards the patient's right
%   (ent.elec_dir = 'right') or left ('left').
%   Anatomical axes come from ent.ventral_is_ymax / ent.right_is_xmin, the
%   same flags idx_make_ops uses for the u/v image coordinates.
%   Stimulation patterns refer to electrode indices, so they follow.
%
%   Author: Hoang Nhut Huynh

if ~isfield(ent, 'elec_dir') || isempty(ent.elec_dir), return; end
ne = numel(fmdl.electrode);
P = nan(ne, 2);
for i = 1:ne
    P(i, :) = mean(fmdl.nodes(fmdl.electrode(i).nodes, 1:2), 1);
end
c = mean(fmdl.nodes(:, 1:2), 1);
ventral = [0, 1];  if ~ent.ventral_is_ymax, ventral = -ventral; end
right   = [1, 0];  if ent.right_is_xmin,     right   = -right;   end
if strcmpi(ent.elec_dir, 'left'), right = -right; end
d = P - c;
ang = mod(atan2(d * right', d * ventral'), 2 * pi);   % 0 = ventral, grows towards ent.elec_dir
[off, i1] = min(min(ang, 2 * pi - ang));               % electrode nearest the midline
[~, order] = sort(mod(ang - ang(i1), 2 * pi));
fmdl.electrode = fmdl.electrode(order);
fprintf('idx_order_electrodes: electrode 1 at %.0f deg from the ventral midline\n', rad2deg(off));
end
