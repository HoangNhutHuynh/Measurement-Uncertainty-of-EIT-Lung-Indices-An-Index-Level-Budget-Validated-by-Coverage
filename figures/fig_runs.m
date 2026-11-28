function R = fig_runs()
%FIG_RUNS  Run folders whose saved CSV / MAT files the figures are drawn from.
%   Change a folder here (not in the figure functions) when a result is rerun.
%
%   Author: Hoang Nhut Huynh

root = fullfile(fileparts(fileparts(mfilename('fullpath'))), 'runs');
R.e1_gn    = fullfile(root, 'E1_sim_coverage',      '20261121_190300_lam_real');
R.e1_greit = fullfile(root, 'E1_sim_coverage',      '20261122_125730_greit2d');
R.e2_gn    = fullfile(root, 'E2_sim_costa',         '20261121_193349_lam_real');
R.e2_greit = fullfile(root, 'E2_sim_costa',         '20261122_132315_greit2d');
R.e3       = fullfile(root, 'E3_real_noise_check',  '20261121_184926_real_v3');
R.e4       = fullfile(root, 'E4_real_pleural_dose', '20261121_184928_real_v3');
R.e7       = fullfile(root, 'E7_real_shift',        '20261122_123948_shift_diff_raw');
R.e8       = fullfile(root, 'E8_real_costa',        '20261122_140619_costa_real_edge');
R.e9       = fullfile(root, 'E9_real_eeli',         '20261122_143114_eeli_real');
R.a1       = fullfile(root, 'A1_cluster_ci',        '20261123_122340_rev_m1');      % cluster CIs (Fig. 3)
R.a2       = fullfile(root, 'A2_pooled_contour',    '20261123_153056_rev_pool');    % pooled-contour CoV (Fig. 6)
f = fieldnames(R);
for i = 1:numel(f)
    if ~exist(R.(f{i}), 'dir'), warning('fig_runs: missing %s', R.(f{i})); end
end
end
