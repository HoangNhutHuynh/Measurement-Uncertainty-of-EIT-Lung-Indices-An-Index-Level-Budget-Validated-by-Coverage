function cfg = default_config()
%DEFAULT_CONFIG  Every tunable setting of EIT_IdxUQ (Idea 5: index-level UQ).
%   All fields are written to the run log and diffed against the previous
%   run, so change values in your calling script (cfg.x = ...) rather than
%   inside the experiment functions.
%
%   Author: Hoang Nhut Huynh

root = fileparts(fileparts(mfilename('fullpath')));

% ---- run / logging ------------------------------------------------------
cfg.run.tag        = 'default';  % short label of this trial (folder name)
cfg.run.hypothesis = '';         % write what you expect BEFORE running
cfg.run.root       = fullfile(root, 'runs');
cfg.run.show_figs  = false;      % true: figures pop up on screen
cfg.run.save_figs  = false;      % false: no figures drawn or saved, metrics/CSV only
                                 % true : PNG only (120 dpi), no .fig
cfg.seed           = 1;

% ---- FEM models (2-D) ---------------------------------------------------
% [UNVERIFIED] library names: check with mk_library_model('list').
cfg.model.fine      = 'adult_male_16el_lungs'; % data mesh (different from inv mesh)
cfg.model.inv       = 'adult_male_16el';       % reconstruction mesh
cfg.model.n_elec    = 16;
cfg.model.stim      = [0 1];                   % adjacent drive
cfg.model.meas      = [0 1];                   % adjacent measurement
cfg.model.stim_opts = {'no_meas_current'};
cfg.model.ventral_is_ymax = true;              % [UNVERIFIED] check with show_fem
cfg.model.right_is_xmin   = true;              % patient right on image left

cfg.grid.npix = 32;

% ---- reconstruction (all linear) ----------------------------------------
% 'GN_laplace@lambda', 'GN_noser@lambda', 'GN_tikhonov@lambda' (lambda
% dimensionless, see idx_make_ops). Several lambdas of one method give the
% index-vs-lambda sensitivity curve. GREIT is not available on 2-D meshes
% (mk_GREIT_model in EIDORS 3.12 is 3-D only).
cfg.recon.methods = {'GN_laplace@0.03', 'GN_noser@0.03', 'GN_tikhonov@0.03'};
cfg.recon.sign    = -1;          % image = sign*delta_sigma -> inspiration > 0
cfg.recon.greit_ntrain = 1500;   % GREIT2D: training targets
cfg.recon.greit_rt     = 0.04;   % GREIT2D: target disc radius (normalised)
cfg.recon.greit_sigma  = 0.06;   % GREIT2D: desired blob width (~ NOSER@1 PSF sigma 0.056)
cfg.recon.greit_seed   = 5;

% ---- indices ------------------------------------------------------------
cfg.index.roi_frac       = 0.20; % functional ROI threshold for GI/CoV/RL
cfg.index.costa_roi_frac = 0.20;

% ---- breath detection ---------------------------------------------------
cfg.breath.band_hz       = [0.1 1.5];
cfg.breath.smooth_frac   = 0.15; % moving-mean window / breathing period
cfg.breath.min_dist_frac = 0.6;  % min peak distance / breathing period
cfg.breath.min_amp_frac  = 0.3;  % drop breaths smaller than this * median

% ---- uncertainty --------------------------------------------------------
cfg.uq.method    = 'both';       % 'mc' | 'delta' | 'both'
cfg.uq.sd_source = 'mc';         % SD used for intervals: 'mc' | 'delta'
cfg.uq.n_mc      = 60;           % perturbation samples per estimate
cfg.uq.noise_cov = 'static';     % simulation: 'true' | 'static' | '2nd_diff'
cfg.uq.shrink    = 0.2;          % covariance shrinkage towards its diagonal
cfg.uq.level     = 0.95;

% ---- simulation ---------------------------------------------------------
cfg.sim.fs          = 13;        % frame/s (Goe-MF II rate)
cfg.sim.rr          = 20;        % breaths/min
cfg.sim.n_static    = 100;       % static frames for noise estimation
cfg.sim.n_breaths_A = 6;
cfg.sim.n_breaths_B = 4;         % after the EELI step
cfg.sim.sigma_bg    = 1.0;
cfg.sim.sigma_lung  = 0.5;
cfg.sim.sigma_heart = 2.0;
cfg.sim.tidal       = 0.20;      % relative lung conductivity drop at end-insp
cfg.sim.eeli        = 0.10;      % relative drop of the EELI step (segment B)
cfg.sim.vt_jitter   = 0.0;       % breath-to-breath tidal amplitude SD
cfg.sim.vd_grad     = 0.6;       % ventral->dorsal ventilation gradient
cfg.sim.left_factor = 0.9;       % left-lung ventilation factor
cfg.sim.eeli_grad   = 0.5;       % dorsal weighting of the EELI step
cfg.sim.patch_sd    = 0.3;       % log-amplitude of smooth patchiness
cfg.sim.patch_n     = 6;
cfg.sim.patch_len   = 0.12;
cfg.sim.patch_seed  = 7;
cfg.sim.noise_hetero = 0.3;      % log-SD of channel noise levels
cfg.sim.noise_seed  = 11;
cfg.sim.anat.lung_c  = [0.28 0.55];   % (u, v) of the right lung, mirrored for left
cfg.sim.anat.lung_r  = [0.18 0.32];
cfg.sim.anat.heart_c = [0.60 0.32];
cfg.sim.anat.heart_r = [0.14 0.13];

% ---- resolution harmonisation -------------------------------------------
cfg.harm.sigma = 0.08;           % target PSF width (normalised units)
cfg.harm.beta  = 0.01;           % noise weight (dimensionless)

% ---- E1: coverage under noise / rotation / shape mismatch ---------------
cfg.e1.aspect_m    = [0 0.03 0.06 0.10];
cfg.e1.rot_deg     = [0 10];
cfg.e1.snr_db      = 30;
cfg.e1.n_outer     = 40;         % noise realisations per scenario
cfg.e1.calib_max_m = 0.03;       % calibration family: m <= this and rot = 0
cfg.e1.n_ens         = 100;      % model-error ensemble size (noise-free, 3 solves each)
cfg.e1.ens_seed      = 31;
cfg.e1.ens_m_range   = [-0.10 0.10];   % prior on shape distortion m
cfg.e1.ens_rot_range = [-15 15];       % prior on belt rotation (deg)
cfg.e1.mod_target_blur = [1 0 0 0];    % per index (GI,CoV,RL,dEELI_rel): 1 = model error
                                       % measured against the PSF-blurred truth
cfg.e1.mod_stat        = 'rms';        % 'rms' | 'q95' (see E1_sim_coverage); q95 run
                                       % gave narrower intervals and lower coverage
cfg.e1.n_prior         = 40;           % C5: test scenarios drawn from the prior
cfg.e1.n_prior_rep     = 10;           % noise realisations per test scenario
cfg.e1.prior_seed      = 57;           % independent of ens_seed

% ---- E2: Costa OD/CL on a simulated decremental PEEP trial ---------------
cfg.e2.aspect_m      = 0.03;
cfg.e2.peep          = 20:-2:6;
cfg.e2.dp            = 10;       % driving pressure (cmH2O)
cfg.e2.pbest_ventral = 8;
cfg.e2.pbest_dorsal  = 16;
cfg.e2.width         = 6;        % width of the pixel compliance curve (cmH2O)
cfg.e2.tidal         = 0.25;
cfg.e2.aer_per_cmH2O = 0.005;    % EELI change per cmH2O (realism only)
cfg.e2.n_breaths     = 4;
cfg.e2.n_outer       = 20;
cfg.e2.snr_db        = 30;
cfg.e2.costa_fits    = {'none', 'poly2', 'poly3', 'movmean3'};  % per-pixel curve fit
cfg.e2.n_ens         = 40;       % model-error ensemble (prior = cfg.e1.ens_*_range)
cfg.e2.ens_seed      = 41;
cfg.e2.n_prior       = 20;       % prior test scenarios (with noise)
cfg.e2.n_prior_rep   = 5;        % noise realisations per prior scenario
cfg.e2.prior_seed    = 67;

% ---- E3: predicted vs observed breath-to-breath SD (real data) ----------
cfg.e3.items  = struct('dataset', {'gh_pleural_cavity'}, 'file', {'ref'}, 'frames', {[]});
% Real data: dimensionless lambda ~1 (= EIDORS hyperparameter 0.03 for NOSER
% on the pig mesh, diag_real_recon); lambda 0.03 gives a speckled image.
cfg.real.elec_dir = '';          % '' = data_registry; 'right' / 'left' overrides it
cfg.e3.method = 'GN_noser@1';

% ---- E4: gh_pleural_cavity dose-response --------------------------------
cfg.e4.dataset   = 'gh_pleural_cavity';
cfg.e4.method    = 'GN_noser@1';
cfg.e4.n_boot    = 1000;
cfg.e4.block_len = 3;            % breaths per bootstrap block
cfg.e4.pair      = {'air_in', 'air_out'};   % reversibility pair ({} = none)

% ---- E5: EELI / CoV vs PEEP steps ---------------------------------------
cfg.e5.dataset    = 'dargaville_icm2010';
cfg.e5.method     = 'GN_noser@1';
cfg.e5.n_boot     = 1000;
cfg.e5.block_len  = 3;
cfg.e5.ref_frames = 100;         % reference = mean of the first frames

% ---- E7: bias-shifted intervals on the real pig data -------------------------
cfg.e7.datasets = {'gh_pleural_cavity', 'dargaville_icm2010'};
cfg.e7.method   = 'GN_noser@1';      % as E3-E5
cfg.e7.n_ens    = 100;               % pig-mesh model-error ensemble (prior = cfg.e1)
cfg.e7.ens_seed = 71;
% second state per index, same geometry (baselines: vd_grad 0.6, patch_sd 0.3);
% order must match E7 (GI first, then CoV)
cfg.e7.diff = struct('index',  {'GI', 'CoV'}, ...
                     'field',  {'patch_sd', 'vd_grad'}, ...
                     'values', {[0.1 0.2 0.45 0.6], [0 0.3 0.9 1.2]});

% ---- E8: Costa on the real decremental PEEP trials ----------------------------
cfg.e8.dataset   = 'dargaville_icm2010';
cfg.e8.method    = 'GN_noser@1';
cfg.e8.peep      = [25 20 15 10 5 0];   % decremental limb (PEEP levels INFERRED, see data_registry)
cfg.e8.dp        = 10;                  % driving pressure: peak = PEEP + 10 cmH2O
cfg.e8.fits      = {'none', 'poly2'};
cfg.e8.n_ens     = 60;
cfg.e8.ens_seed  = 81;
cfg.e8.n_boot    = 500;
cfg.e8.block_len = 3;

% ---- E9: amplitude-matched model-error interval for EELI_rel (real data) ------
% dataset, method, bootstrap and reference frames are taken from cfg.e5
cfg.e9.n_ens     = 60;
cfg.e9.ens_seed  = 91;
cfg.e9.amp_eeli  = [0.02 0.05 0.1 0.2 0.3 0.4 0.5 0.6];  % relative lung conductivity drop
cfg.e9.amp_tidal = [0.01 0.02 0.05 0.1 0.2 0.3];         % (lung sigma stays > 0)

% ---- E10: coverage with an unknown ventilation pattern (review C1, M1, M3) ----
cfg.e10.methods      = {'GN_laplace@0.3', 'GN_laplace@1', 'GN_noser@0.3', 'GN_noser@1', ...
                        'GN_tikhonov@1', 'GREIT2D@0.01', 'GREIT2D@0.1', 'GREIT2D@1'};
cfg.e10.n_ens        = 100;            % ensemble draws (geometry prior = cfg.e1)
cfg.e10.ens_seed     = 31;             % = cfg.e1.ens_seed: same geometry draws as E1
cfg.e10.ens_pat_seed = 101;
cfg.e10.n_contrast   = 4;              % second states per ensemble draw (gain model)
cfg.e10.n_prior      = 40;
cfg.e10.n_prior_rep  = 10;
cfg.e10.prior_seed   = 57;             % = cfg.e1.prior_seed: same test geometries as E1
cfg.e10.prior_pat_seed = 103;
cfg.e10.diff_indices = {'GI', 'CoV', 'RL'};
cfg.e10.n_boot       = 2000;           % cluster bootstrap over test draws
cfg.e10.boot_seed    = 105;
cfg.e10.case_seed    = 7001;           % per-test-case global stream, shared with A3 (review 2026-11-27, M1); [] = old behavior
% pattern prior centred on the cfg.sim values used so far
cfg.e10.pattern = struct('vd_grad', [0.2 1.0], 'left_factor', [0.75 1.05], ...
    'patch_sd', [0.15 0.45], 'eeli_grad', [0.2 0.8], 'lung_c_jit', 0.03, 'lung_r_jit', 0.10);
% second state of the same subject (within-subject test)
cfg.e10.contrast = struct('d_vd_grad', [-0.4 0.4], 'f_patch_sd', [0.5 1.5]);

% ---- E11: porcine ensembles under other contours / patterns (review M7, C1) ----
cfg.e11.dataset  = 'dargaville_icm2010';
cfg.e11.method   = 'GN_noser@1';
cfg.e11.contours = {'pig_23kg', 'neonate', 'adult_male'};   % shape_library names
cfg.e11.m_offset = [0 -0.15 0.15];   % centre of the shape prior
cfg.e11.patterns = {'fixed', 'random'};
cfg.e11.n_ens    = 100;
cfg.e11.ens_seed = 71;               % = cfg.e7.ens_seed
cfg.e11.pat_seed = 111;
cfg.e11.e7_dir   = fullfile(cfg.run.root, 'E7_real_shift', '20261122_123948_shift_diff_raw');

% ---- A1: cluster-bootstrap CIs of the published coverages (review M1) ---------
cfg.a1.e1_dirs   = {fullfile(cfg.run.root, 'E1_sim_coverage', '20261121_190300_lam_real'), ...
                    fullfile(cfg.run.root, 'E1_sim_coverage', '20261122_125730_greit2d')};
cfg.a1.e2_dirs   = {fullfile(cfg.run.root, 'E2_sim_costa', '20261121_193349_lam_real'), ...
                    fullfile(cfg.run.root, 'E2_sim_costa', '20261122_132315_greit2d')};
cfg.a1.keep      = {'^GN_', '^GREIT'};   % which methods to take from each folder (paper choice)
cfg.a1.e1_rep    = 10;                   % = cfg.e1.n_prior_rep of those runs
cfg.a1.n_boot    = 4000;
cfg.a1.boot_seed = 107;

% ---- A2: porcine terms with the nominal contour inside the prior (follow-up of E11) ----
cfg.a2.dataset = 'dargaville_icm2010';
cfg.a2.e11_dir = fullfile(cfg.run.root, 'E11_real_contour', '20261123_122345_rev_contour');
cfg.a2.e7_dir  = cfg.e11.e7_dir;
cfg.a2.pools(1).name = 'pig_fixed';   % = E7 / paper: one contour, fixed pattern
cfg.a2.pools(1).contours = {'pig_23kg'};
cfg.a2.pools(1).m_offset = 0;
cfg.a2.pools(1).patterns = {'fixed'};
cfg.a2.pools(2).name = 'pig_random';  % one contour, random pattern
cfg.a2.pools(2).contours = {'pig_23kg'};
cfg.a2.pools(2).m_offset = 0;
cfg.a2.pools(2).patterns = {'random'};
cfg.a2.pools(3).name = 'contour3';    % three contours, prior centred at m = 0, random pattern
cfg.a2.pools(3).contours = {'pig_23kg', 'neonate', 'adult_male'};
cfg.a2.pools(3).m_offset = 0;
cfg.a2.pools(3).patterns = {'random'};
cfg.a2.pools(4).name = 'all9';        % three contours x three prior centres, random pattern
cfg.a2.pools(4).contours = {'pig_23kg', 'neonate', 'adult_male'};
cfg.a2.pools(4).m_offset = [-0.15 0 0.15];
cfg.a2.pools(4).patterns = {'random'};

% ---- E10 misspecified prior (study map C3): test draws wider than the ensemble ----
% ensemble terms reused from the E10 run (same cfg.e10.methods); test seeds as E10
cfg.e10m.ens_from = fullfile(cfg.run.root, 'E10_sim_pattern', '20261123_124001_rev_pattern');
wide_pat = struct('vd_grad', [0 1.2], 'left_factor', [0.6 1.1], 'patch_sd', [0.1 0.6], ...
    'eeli_grad', [0 1], 'lung_c_jit', 0.05, 'lung_r_jit', 0.15);
cfg.e10m.scen(1) = struct('name', 'mis_geom', 'test_m_range', [-0.15 0.15], ...
    'test_rot_range', [-25 25], 'test_pattern', cfg.e10.pattern);
cfg.e10m.scen(2) = struct('name', 'mis_pattern', 'test_m_range', cfg.e1.ens_m_range, ...
    'test_rot_range', cfg.e1.ens_rot_range, 'test_pattern', wide_pat);
cfg.e10m.scen(3) = struct('name', 'mis_both', 'test_m_range', [-0.15 0.15], ...
    'test_rot_range', [-25 25], 'test_pattern', wide_pat);

% ---- E12: within-subject intervals on real data with a known change (study map C2) ----
cfg.e12.datasets   = {'gh_pleural_cavity', 'dargaville_icm2010'};
cfg.e12.method     = cfg.e7.method;
cfg.e12.n_ens      = cfg.e7.n_ens;
cfg.e12.ens_seed   = cfg.e7.ens_seed;     % GI / CoV terms reproduce E7
% contrasts of the gain model, order GI, CoV, RL (GI, CoV as cfg.e7.diff)
cfg.e12.diff = struct('index',  {'GI', 'CoV', 'RL'}, ...
                      'field',  {'patch_sd', 'vd_grad', 'left_factor'}, ...
                      'values', {[0.1 0.2 0.45 0.6], [0 0.3 0.9 1.2], [0.6 0.75 1.05 1.2]});
cfg.e12.splits      = {'halves', 'oddeven'};
cfg.e12.skip_frac   = 0.1;                % drop the first 10% of breaths of a unit
cfg.e12.min_breaths = 3;                  % per half
cfg.e12.n_boot      = 2000;               % bootstrap over recordings (files)
cfg.e12.boot_seed   = 121;
% HYPOTHESISED sign of (index at volume v - index at 0 ml); NaN = no hypothesis
cfg.e12.expect = struct('GI', NaN, 'CoV', NaN, 'RL', -1);

% ---- A3: external uncertainty baselines on the E10 test draws (panel review, risk 2) ----
cfg.a3.ens_from    = cfg.e10m.ens_from;   % paper terms (shiftP, modP, cal) of the E10 run
cfg.a3.n_cal       = 200;                 % calibration draws for AEA, quantile and conformal
cfg.a3.cal_seed    = 131;                 % independent of ensemble (31/101) and test (57/103)
cfg.a3.n_prior_rep = cfg.e10.n_prior_rep;
cfg.a3.n_boot      = cfg.e10.n_boot;      % same resamples as E10 (review 2026-11-27, M1)
cfg.a3.boot_seed   = cfg.e10.boot_seed;   % was 133

% --- A4: Monte Carlo convergence of s_n (review 2026-11-27, M3) -----------
cfg.a4.methods   = cfg.e10.methods;
cfg.a4.n_draws   = 10;                    % geometries from the ensemble prior
cfg.a4.n_rep     = 4;                     % noise realizations per geometry
cfg.a4.n_mc_list = [60 1000];             % last entry = reference
cfg.a4.seed      = 141;

% ---- E6: cross-device harmonisation (simulation) ------------------------
cfg.e6.dev = struct( ...
    'model',      {'adult_male_16el', 'adult_male_32el'}, ...
    'model_fine', {'adult_male_16el_lungs', 'adult_male_32el_lungs'}, ...
    'n_elec',     {16, 32}, ...
    'stim',       {[0 1], [0 5]}, ...
    'meas',       {[0 1], [0 5]}, ...
    'stim_opts',  {{'no_meas_current'}, {'no_meas_current'}});
cfg.e6.method        = 'GN_laplace@0.03';
cfg.e6.aspect_m      = 0.03;
cfg.e6.n_anat        = 12;
cfg.e6.anat_seed     = 21;
cfg.e6.vd_grad_range = [-0.5 1.0];
cfg.e6.left_range    = [0.7 1.2];
cfg.e6.snr_db        = 30;
cfg.e6.n_breaths     = 6;
end
