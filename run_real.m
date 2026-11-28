%RUN_REAL  Real-data experiments E3, E4, E5 (fill data/data_registry.m first).
%   Order: E3 (inspect figure: sign, breaths, orientation) -> E4 -> E5 -> E7 -> E8.
%   E5 runs in INSPECT mode until the PEEP segment tables are filled in.
%
%   Author: Hoang Nhut Huynh

setup_idxuq();   % EIDORS in <this folder>\eidors-v3.12-ng (see setup_idxuq)

cfg = default_config();
cfg.run.tag = 'real_v3';   % NOSER lambda 1, gh elec_dir left, Dargaville g08 segments

cfg.run.hypothesis = 'observed/predicted per-breath SD >= 1 (physiology adds scatter)';
run_experiment(@E3_real_noise_check, cfg);

% left/right: settled by run real_v2 (data_registry: gh elec_dir = 'left')
cfg.run.hypothesis = 'air: yG and yR increase with volume, LR > 0.5; fluid: decrease';
run_experiment(@E4_real_pleural_dose, cfg);

cfg.run.hypothesis = ['EELI_rel monotone with PEEP on both limbs (rho near +1); ' ...
                      'falling limb above rising limb (hysteresis)'];
run_experiment(@E5_real_peep_trend, cfg);

cfg.run.hypothesis = ['on the pig data the bias-shifted interval moves CoV / GI by more ' ...
                      'than the noise-only half-width (noise interval excludes the corrected point)'];
run_experiment(@E7_real_shift, cfg);

cfg.run.hypothesis = ['decremental-limb Costa on the pig data: Pcross shifted by b_mod, ' ...
                      'noise-only interval excludes the shifted value'];
run_experiment(@E8_real_costa, cfg);

cfg.run.hypothesis = ['amplitude-matched model-error correction of EELI_rel: ordering (Spearman ' ...
                      'rho per limb) unchanged in every ensemble draw; hysteresis stays > 0'];
run_experiment(@E9_real_eeli, cfg);
