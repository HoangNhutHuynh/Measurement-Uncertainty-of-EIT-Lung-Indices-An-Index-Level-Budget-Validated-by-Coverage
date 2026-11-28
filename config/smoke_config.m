function cfg = smoke_config(cfg)
%SMOKE_CONFIG  Tiny sizes to check that everything runs (minutes, not hours).
%   cfg = smoke_config(default_config());
%   Results of a smoke run mean nothing; it only exercises the code paths.
%
%   Author: Hoang Nhut Huynh

cfg.run.tag = ['smoke_' cfg.run.tag];
cfg.recon.methods = {'GN_laplace@0.03', 'GN_noser@0.03'};
cfg.uq.n_mc = 5;
cfg.sim.n_static = 60;
cfg.sim.n_breaths_A = 3;
cfg.sim.n_breaths_B = 2;
cfg.e1.aspect_m = [0 0.06];
cfg.e1.rot_deg = 0;
cfg.e1.n_outer = 3;
cfg.e1.n_ens = 3;
cfg.e1.n_prior = 2;
cfg.e1.n_prior_rep = 2;
cfg.e2.peep = [16 12 8];
cfg.e2.n_breaths = 3;
cfg.e2.n_outer = 2;
cfg.e2.n_ens = 2;
cfg.e2.n_prior = 2;
cfg.e2.n_prior_rep = 1;
cfg.e4.n_boot = 50;
cfg.e5.n_boot = 50;
cfg.e6.n_anat = 2;
cfg.e9.n_ens = 3;
cfg.e10.methods = cfg.recon.methods;
cfg.e10.n_ens = 3;
cfg.e10.n_contrast = 2;
cfg.e10.n_prior = 3;
cfg.e10.n_prior_rep = 2;
cfg.e10.n_boot = 50;
cfg.e11.contours = {'pig_23kg', 'neonate'};
cfg.e11.m_offset = 0;
cfg.e11.n_ens = 3;
cfg.a1.n_boot = 50;
cfg.e12.n_ens = 3;
cfg.e12.n_boot = 50;
cfg.a3.n_cal = 6;
cfg.a3.n_boot = 50;
cfg.a4.methods = cfg.recon.methods;
cfg.a4.n_draws = 2;
cfg.a4.n_rep = 1;
cfg.a4.n_mc_list = [10 40];
cfg.a3.ens_from = '';
end
