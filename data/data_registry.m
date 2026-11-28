function reg = data_registry()
%DATA_REGISTRY  Paths and metadata of the EIDORS contributed datasets.
%   File names are taken from the EIDORS data pages (checked 2026-11-21).
%   Download and unzip each archive into <root>\<dataset folder>; files are
%   searched below that folder first and then anywhere below <root> (file
%   names are unique across the datasets; gh_data_2006.zip unpacks to pig_data\).
%     gh_pleural_cavity   https://eidors3d.sourceforge.net/data_contrib/gh_pleural_cavity/gh_data_2006.zip
%     Dargaville-ICM2010  https://eidors3d.sourceforge.net/data_contrib/Dargaville-ICM2010/Dargaville-ICM2010-data-g08.zip
%                         https://eidors3d.sourceforge.net/data_contrib/Dargaville-ICM2010/Dargaville-ICM2010-data-g10.zip
%     if-peep-acute-lung-injury
%                         https://eidors3d.sourceforge.net/data_contrib/if-peep-acute-lung-injury/if_data_2003.zip
%
%   Each entry needs: model, n_elec, stim, meas, stim_opts, format, fs,
%   sign, ventral_is_ymax, right_is_xmin, elec_dir (+ dataset-specific fields).
%   Run E3 first and read its numeric checks: TV>0 fraction near 1 (else
%   flip sign) and TV centroid (u, v) near (0.5, 0.5-0.6) (else check the
%   orientation flags).
%
%   Author: Hoang Nhut Huynh

% default: <code folder>\EIDORS_data (e.g. D:\Nhut\EIT_IdxUQ\EIDORS_data);
% put an absolute path here if the data live elsewhere
root = fullfile(fileparts(fileparts(mfilename('fullpath'))), 'EIDORS_data');

% ---- common Goe-MF II settings (16 electrodes, adjacent) ----------------
goe.n_elec    = 16;
goe.stim      = [0 1];                % adjacent drive, as mk_stim_patterns(16,1,'{ad}','{ad}')
goe.meas      = [0 1];                % in the EIDORS tutorial if_peep_trial
goe.stim_opts = {'no_meas_current'};  % 208 measurements per frame; idx_load_frames checks M
goe.format    = '';                   % '' = eidors_readdata detects from the .get extension
goe.sign      = -1;                   % [UNVERIFIED] E3: TV>0 fraction must be near 1
% Orientation of the pig_23kg shape: the EIDORS tutorial if_peep_trial labels
% 'Ventral' below the model (y min) and 'Right' on the left (x min).
goe.ventral_is_ymax = false;          % [UNVERIFIED] confirm with the E3 centroid
goe.right_is_xmin   = true;
% Data pages: 16 electrodes numbered clockwise, #1 at the sternum, #5 on the
% right side (Dargaville page) -> renumber the 2-D mesh accordingly.
goe.elec_dir  = 'right';

% ---- gh_pleural_cavity: 0/100/200/300 ml right pleural air / fluid -------
e = goe;
e.model = 'pig_23kg_16el';
e.fs    = 13;
% Page: 'numbered clockwise, #1 at the top' (no viewing convention). E4 run
% 20261121 real_v2: with 'left' the injected (right-side) air gives
% LR 0.81-0.86 and the fluid LR -0.96..-0.98; with 'right' LR 0.04-0.09.
e.elec_dir = 'left';
d = fullfile(root, 'gh_pleural_cavity');
e.ref_file = find_data(root, d, 'goev354005.get');          % reference for all difference images
e.series(1).name    = 'air_in';
e.series(1).volumes = [0 100 200 300];
e.series(1).files   = find_data(root, d, {'goev354003_1-186.get', 'goev354003_215-325.get', ...
                                    'goev354003_361-512.get', 'goev354003_512-1560.get'});
e.series(2).name    = 'air_out';                       % air withdrawn: 300 -> 0 ml
e.series(2).volumes = [300 200 100 0];
e.series(2).files   = find_data(root, d, {'goev354004_1-182.get', 'goev354004_218-364.get', ...
                                    'goev354004_400-554.get', 'goev354004_702-1560.get'});
e.series(3).name    = 'fluid_in';                      % Ringer solution
e.series(3).volumes = [0 100 200 300];
e.series(3).files   = find_data(root, d, {'goev354008_2-270.get', 'goev354008_410-594.get', ...
                                    'goev354008_727-856.get', 'goev354008_947-1559.get'});
reg.gh_pleural_cavity = e;

% ---- Dargaville-ICM2010: 2 piglets x 3 states, PEEP 0 -> 25 -> 0 ---------
e = goe;
e.model = 'pig_23kg_16el';
e.fs    = 13;
d = fullfile(root, 'Dargaville-ICM2010');
% g10 baseline: the page names both g10-c003.get and g10-c005.get; the one
% present in the zip is used.
e.files = find_data(root, d, {'g08-c003.get', 'g08-c017.get', 'g08-c035.get', ...
                        {'g10-c005.get', 'g10-c003.get'}, 'g10-c019.get', 'g10-c029.get'});
e.labels = {'g08_normal', 'g08_lavage', 'g08_surfactant', ...
            'g10_normal', 'g10_lavage', 'g10_surfactant'};
% One matrix per file, rows = [start_frame end_frame PEEP limb] (end-insp
% frames of the breaths kept), limb 1 = increasing, 2 = decreasing.
% Read off the EELI traces of E5 run 20261121_184518 (INSPECT): 6 rising and
% 5 falling plateaus per file. The page gives 0 -> 25 -> 0 cmH2O but no step
% size, so PEEP = 0:5:25 is INFERRED from the plateau count. Per step the
% transition breath (first jump of the end-inspiratory value) and the next
% breath are dropped. File 3 (g08-c035) shows 6 falling transitions with
% irregular spacing, so its steps are ambiguous and it is left out.
% g10 (run 20261121_185740_real_g10): transitions taken as the jumps of the
% end-inspiratory value (peak pressure = PEEP + 10), ~188 frames apart.
% g10-c019 and g10-c029: both limbs clear (a further drop after the last
% 0-PEEP plateau, after a gap in breaths, is outside the trial and dropped).
% g10-c005: the falling-limb transitions fit two different 188-frame chains,
% so only its rising limb is used.
e.segments = cell(1, numel(e.files));
e.segments{1} = [ 182  370  0 1;  482  558  5 1;  669  782 10 1;  894  932 15 1;
                 1045 1083 20 1; 1195 1270 25 1; 1421 1459 20 2; 1609 1647 15 2;
                 1760 1873 10 2; 1987 2062  5 2; 2175 2250  0 2];
e.segments{2} = [  92  318  0 1;  431  469  5 1;  582  657 10 1;  770  845 15 1;
                  958 1033 20 1; 1146 1221 25 1; 1334 1409 20 2; 1522 1597 15 2;
                 1711 1786 10 2; 1899 1975  5 2; 2086 2311  0 2];
e.segments{4} = [ 137  250  0 1;  363  438  5 1;  550  626 10 1;  737  813 15 1;
                  925 1038 20 1; 1152 1301 25 1];
e.segments{5} = [ 120  271  0 1;  383  534  5 1;  647  684 10 1;  797  872 15 1;
                  985 1060 20 1; 1173 1210 25 1; 1323 1398 20 2; 1511 1586 15 2;
                 1700 1775 10 2; 1888 1963  5 2; 2075 2113  0 2];
e.segments{6} = [ 115  228  0 1;  341  416  5 1;  529  567 10 1;  680  755 15 1;
                  867  905 20 1; 1018 1055 25 1; 1168 1243 20 2; 1357 1432 15 2;
                 1545 1583 10 2; 1734 1772  5 2; 1921 1959  0 2];
reg.dargaville_icm2010 = e;

% ---- if-peep-acute-lung-injury: 1 pig, before / after surfactant ---------
e = goe;
e.model = 'pig_23kg_16el';
e.fs    = 13;
d = fullfile(root, 'if-peep-acute-lung-injury');
e.files  = find_data(root, d, {'p1130107.get', 'p1130122.get'});
e.labels = {'lavage', 'surfactant'};
e.segments = cell(1, numel(e.files));   % PEEP levels not stated: use step index as PEEP
reg.if_peep_ali = e;
end

% =========================================================================
function p = find_data(root, d, names)
% full path of each file below folder d, else anywhere below root. A cell
% inside names lists alternatives (first one found wins). A missing file
% keeps its expected path so that idx_load_frames reports it.
one = ~iscell(names);
if one, names = {names}; end
p = cell(size(names));
for i = 1:numel(names)
    alt = names{i}; if ~iscell(alt), alt = {alt}; end
    p{i} = fullfile(d, alt{1});
    for a = 1:numel(alt)
        hit = dir(fullfile(d, '**', alt{a}));
        if isempty(hit), hit = dir(fullfile(root, '**', alt{a})); end
        if ~isempty(hit), p{i} = fullfile(hit(1).folder, hit(1).name); break; end
    end
end
if one, p = p{1}; end
end
