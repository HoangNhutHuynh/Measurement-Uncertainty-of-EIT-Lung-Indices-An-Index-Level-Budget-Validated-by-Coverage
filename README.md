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
run_revision.m           later experiments (E10-E12, A1-A4), selected by flags
config/default_config.m  every tunable parameter (all values are written to the run log)
config/smoke_config.m    tiny sizes to check that the code runs
core/                    reconstruction operators, indices, uncertainty, Costa analysis
sim/                     analytic anatomy, time series, ground truth, noise model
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
