function [ops, cfgd] = idx_real_setup(ent, cfg, spec)
%IDX_REAL_SETUP  Reconstruction operator for a dataset entry of data_registry.
%   Orientation and sign flags of the entry override cfg.model / cfg.recon.
%
%   Author: Hoang Nhut Huynh

if isfield(cfg, 'real') && isfield(cfg.real, 'elec_dir') && ~isempty(cfg.real.elec_dir)
    ent.elec_dir = cfg.real.elec_dir;
end
cfgd = cfg;
cfgd.model.ventral_is_ymax = ent.ventral_is_ymax;
cfgd.model.right_is_xmin   = ent.right_is_xmin;
cfgd.recon.sign            = ent.sign;
fmdl = idx_make_fmdl(ent.model, ent, 0);
fmdl = idx_order_electrodes(fmdl, ent);      % device electrode 1 at the sternum
ops  = idx_make_ops(spec, fmdl, cfgd);
end
