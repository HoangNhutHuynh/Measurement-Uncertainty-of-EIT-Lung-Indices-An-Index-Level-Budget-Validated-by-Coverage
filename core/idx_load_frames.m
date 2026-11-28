function V = idx_load_frames(file, ent, M)
%IDX_LOAD_FRAMES  Read an EIDORS contributed-data file (M x T voltages).
%   The frame rate is taken from data_registry, not from file headers
%   (the chb_child_acute_lung_injury page warns that its .prl header is wrong).
%
%   Author: Hoang Nhut Huynh

if exist(file, 'file') ~= 2
    error('IdxUQ:nofile', 'Data file not found:\n  %s\nEdit data/data_registry.m.', file);
end
if isfield(ent, 'format') && ~isempty(ent.format)
    vv = eidors_readdata(file, ent.format);
else
    vv = eidors_readdata(file);
end
V = real(double(vv));
% Goe-MF II files hold all n_elec^2 measurements, including those on the
% current-carrying electrodes; keep the ones the model uses, with the
% meas_select mask of mk_stim_patterns (what EIDORS' own filt_data does)
if nargin >= 3 && size(V, 1) == ent.n_elec^2 && size(V, 1) ~= M
    [~, ms] = mk_stim_patterns(ent.n_elec, 1, ent.stim, ent.meas, ent.stim_opts, 1);
    if nnz(ms) == M, V = V(logical(ms), :); end
end
if nargin >= 3 && size(V, 1) ~= M
    error('IdxUQ:nmeas', ['%s has %d measurements per frame, the model expects %d. ', ...
        'Check stim/meas/stim_opts in data_registry.m.'], file, size(V, 1), M);
end
end
