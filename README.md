# EIT_IdxUQ: index-level measurement uncertainty for lung EIT

Author: **Hoang Nhut Huynh**

MATLAB code, experiments, run results and run history for an index-level
uncertainty budget of electrical impedance tomography (EIT) lung indices:
global inhomogeneity (GI), center of ventilation (CoV), right-lung fraction
(RL), relative change in end-expiratory lung impedance (dEELI_rel) and the
Costa collapse / overdistension curves with their crossing pressure.

The budget has three terms: measurement noise (Monte Carlo propagation),
finite spatial resolution, and model error from thorax-shape and
belt-position mismatch (ensemble). Intervals are validated by
prior-averaged coverage in simulation and applied to public porcine
recordings from the EIDORS contributed data.

## Requirements

- MATLAB R2019b or later, core MATLAB only (no toolboxes, no parfor)
- EIDORS v3.12-ng, unpacked as `eidors-v3.12-ng/` next to `setup_idxuq.m`
- Python 3 with matplotlib and numpy, only for `figures/graphical_abstract.py`

## Data

Raw recordings are not included. Download the zip files from the EIDORS
contributed data pages and unpack each into a subfolder of `EIDORS_data/`
(the registry searches recursively):

| Folder in `EIDORS_data/` | Source |
|---|---|
| `gh_pleural_cavity` | https://eidors3d.sourceforge.net/data_contrib/gh_pleural_cavity/gh_data_2006.zip |
| `Dargaville-ICM2010` | https://eidors3d.sourceforge.net/data_contrib/Dargaville-ICM2010/ (files `Dargaville-ICM2010-data-g08.zip`, `-g10.zip`) |

File names and metadata are in `data/data_registry.m`.

## Layout

```
setup_idxuq.m            paths and EIDORS start-up (all paths relative to this folder)
run_all_sim.m            simulation experiments (E1, E2; E6 is run directly)
run_real.m               real-data experiments (E3-E5, E7-E9)
run_revision.m           later experiments (E10-E12, A1-A4), selected by flags;
                         only_p0 = the reruns of 2026-12-02 (see below)
config/default_config.m  every tunable parameter (all values are written to the run log)
config/smoke_config.m    tiny sizes to check that the code runs
core/                    reconstruction operators, indices, uncertainty, Costa analysis
sim/                     analytic anatomy, time series, ground truth, noise model;
                         sim_eeli_rec gives noise-free dEELI_rel through the recording path
logging/                 run_experiment and the run log
experiments/             E1-E12, A1-A4 (one function per experiment)
data/data_registry.m     paths and metadata of the real recordings
figures/                 figure scripts; figures/out holds the exported figures
runs/                    results of every run and the run history
tools/sync_results.bat   copies new runs and figures from the working folder
docs/dev_notes_vi.md     development notes (Vietnamese)
```

## Experiments

| Function | Content |
|---|---|
| E1_sim_coverage | Coverage of noise, mod and shift intervals under noise, belt rotation and shape mismatch |
| E2_sim_costa | Costa collapse / overdistension curves and crossing PEEP with intervals |
| E3_real_noise_check | Predicted against observed per-breath SD on real data |
| E4_real_pleural_dose | Dose response 0-300 ml (pleural air and fluid) |
| E5_real_peep_trend | EELI, CoV and GI per PEEP step |
| E6_sim_harmonize | Common target PSF across reconstructors |
| E7_real_shift | Bias-shifted model-error intervals on the porcine data |
| E8_real_costa | Costa analysis of the decremental PEEP limbs |
| E9_real_eeli | Model-error correction and interval for dEELI_rel |
| E10_sim_pattern | Coverage with an unknown ventilation pattern; within-subject intervals; wider test priors |
| E11_real_contour | Porcine model-error terms under other contours and patterns |
| E12_real_known_change | Within-subject intervals on recordings without change and with known volume steps |
| A1_cluster_ci | Cluster-bootstrap confidence intervals of the coverages |
| A2_pooled_contour | Porcine terms with the contour inside the prior |
| A3_baselines | First-order approximation-error, empirical-quantile and split-conformal baselines |
| A4_nmc_check | Convergence of the Monte Carlo noise SD (60 against 1000 samples) |

## Running

```matlab
setup_idxuq();
cfg = smoke_config(default_config());
run_experiment(@E1_sim_coverage, cfg);   % a few minutes, checks the code
```

Then set `smoke = false` in `run_all_sim.m`, `run_real.m` or `run_revision.m`.
All random streams are seeded in `config/default_config.m`; the test cases
of E10 and A3 share per-case streams (`cfg.e10.case_seed`).

## Run results and history

Each run writes `runs/<experiment>/<date>_<time>_<tag>/` with its
configuration (`config.txt`, `config.mat`), console output, metrics and
result tables (CSV, MAT). `runs/RUN_LOG.md` lists every run with its tag,
hypothesis and main metric; `runs/run_index.csv` and `runs/metrics_long.csv`
hold the same information in table form.

Figures are rebuilt from the saved runs with `make_figures()` in `figures/`
(run folders are set in `figures/fig_runs.m`).

## Revision of 2026-12-02

Two corrections after an internal pre-submission review; the runs in the
table below are the ones the manuscript reports.

1. **Matched estimator for dEELI_rel.** The ensembles of E1, E10 and A3 used
   to compute dEELI_rel from three exact states (`sim_states`), while the test
   cases and the real data estimate it from a recording with breath detection.
   The two estimators differ by a fraction of the model-error spread, which
   made the bias-corrected (shift) interval undercover dEELI_rel. The ensembles
   now take dEELI_rel from `sim/sim_eeli_rec.m` (noise-free `sim_recording`
   with `idx_from_frames`); GI, CoV and RL are unchanged bit for bit. With
   this, the shift interval covers dEELI_rel at nominal level for all eight
   reconstructors, and the earlier rule of using the mod interval for
   dEELI_rel ("hybrid") is dropped.
2. **Within-subject interval.** The residual term is divided by the gain:
   `D/k +- z*sqrt((s12/k)^2 + (D*s_k/k^2)^2 + (s_res/k)^2)` (E7, E10, E12).
3. E10 now also saves per-case points, noise SDs and targets (`PA`, `PB`,
   `SA`, `SB`, `TGA`, `TGB` in `E10_results.mat`).

## Runs used in the manuscript

| Result | Run folder (under `runs/`) |
|---|---|
| Error budget, coverage (Table 2, Figs. 2-3) | `E1_sim_coverage/20261202_113454_rev_lam_real_rec`, `E1_sim_coverage/20261202_122345_rev_greit2d_rec` |
| Cluster-bootstrap CIs | `A1_cluster_ci/20261202_125805_rev_m1_rec` |
| Costa simulation (Table 2, Fig. 4) | `E2_sim_costa/20261121_193349_lam_real`, `E2_sim_costa/20261122_132315_greit2d` |
| Random ventilation pattern, within-subject (Table 3) | `E10_sim_pattern/20261202_125822_rev_pattern_rec` |
| Wider test priors | `E10_sim_pattern/20261202_142808_rev_mis_geom_rec`, `..._152640_rev_mis_pattern_rec`, `..._162450_rev_mis_both_rec` |
| External baselines (Table 4) | `A3_baselines/20261202_172331_rev_baselines_rec`, `A3_baselines/20261202_184525_rev_baselines_misboth_rec` |
| Monte Carlo convergence | `A4_nmc_check/20261127_213719_rev_nmc` |
| Porcine terms, PEEP plateaus, within-subject (Tables 5-6, Figs. 6-7) | `E7_real_shift/20261202_195042_shift_diff_eq5` |
| Known change and null splits (Section 3.6) | `E12_real_known_change/20261202_195442_rev_known_change_eq5` |
| Contour and pooled-contour terms | `E11_real_contour/20261123_122345_rev_contour`, `A2_pooled_contour/20261123_153056_rev_pool` |
| Costa analysis of the porcine limbs (Fig. 8) | `E8_real_costa/20261122_140619_costa_real_edge` |
| dEELI_rel correction (Fig. 6) | `E9_real_eeli/20261122_143114_eeli_real` |

Older run folders are kept as run history. `A3_summary.csv` files written
before 2026-11-27 count "not below 0.95" without a floating-point tolerance;
use `A3_coverage.csv` (columns `ci_hi`) instead.
