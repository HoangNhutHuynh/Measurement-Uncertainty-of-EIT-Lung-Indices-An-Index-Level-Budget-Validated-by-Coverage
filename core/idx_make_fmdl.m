function fmdl = idx_make_fmdl(name, mdl, aspect_m)
%IDX_MAKE_FMDL  2-D forward model with a fixed stimulation pattern.
%   fmdl = idx_make_fmdl(name, mdl, aspect_m)
%   name     : '<shape>_<N>el' or '<shape>_<N>el_lungs' (shape from
%              shape_library, e.g. adult_male, pig_23kg, neonate), or 'circle'.
%              The EIDORS presets with these names are 3-D, so the boundary
%              contour is meshed directly in 2-D with ng_mk_2d_model.
%              '_lungs' = same boundary, finer mesh (MAXH*FINE): used as the
%              data-generating mesh so that it differs from the
%              reconstruction mesh (no inverse crime at zero mismatch).
%   mdl      : struct with fields n_elec, stim, meas, stim_opts
%   aspect_m : area-preserving elliptical distortion, x*(1+m), y/(1+m).
%
%   Meshes are cached for the MATLAB session (clear idx_make_fmdl to reset).
%
%   Author: Hoang Nhut Huynh

MAXH  = 0.08;         % element size of the reconstruction mesh (shape units)
FINE  = 0.7;          % data mesh element size = FINE * MAXH
ELEC  = [0.05 10];    % electrode width, local refinement (ng_mk_2d_model)

persistent cache
if isempty(cache), cache = containers.Map(); end
key = sprintf('%s|%d', name, mdl.n_elec);

if isKey(cache, key)
    fmdl = cache(key);
else
    tok = regexp(name, '^(.+)_(\d+)el(_lungs)?$', 'tokens', 'once');
    if strcmpi(name, 'circle')
        im   = mk_common_model('d2c2', mdl.n_elec);
        fmdl = im.fwd_model;
    elseif ~isempty(tok)
        xy = shape_library('get', tok{1}, 'boundary');
        if polyarea_signed(xy) < 0, xy = flipud(xy); end      % counter-clockwise
        h = MAXH;
        if ~isempty(tok{3}), h = FINE * MAXH; end
        fmdl = ng_mk_2d_model({xy, h}, str2double(tok{2}), ELEC);
    else
        fmdl = mk_library_model(name);
    end
    if size(fmdl.elems, 2) ~= 3
        error('IdxUQ:not2D', 'Model "%s" is not a 2-D triangular mesh.', name);
    end
    fmdl.nodes = fmdl.nodes(:, 1:2);
    cache(key) = fmdl;
    fprintf('idx_make_fmdl: %s -> %d nodes, %d elements, %d electrodes\n', ...
        name, size(fmdl.nodes, 1), size(fmdl.elems, 1), numel(fmdl.electrode));
end

if numel(fmdl.electrode) ~= mdl.n_elec
    error('IdxUQ:nelec', 'Model "%s" has %d electrodes, config expects %d.', ...
        name, numel(fmdl.electrode), mdl.n_elec);
end

if nargin >= 3 && aspect_m ~= 0
    c = mean(fmdl.nodes, 1);
    fmdl.nodes(:, 1) = c(1) + (fmdl.nodes(:, 1) - c(1)) * (1 + aspect_m);
    fmdl.nodes(:, 2) = c(2) + (fmdl.nodes(:, 2) - c(2)) / (1 + aspect_m);
end

[st, ms] = mk_stim_patterns(mdl.n_elec, 1, mdl.stim, mdl.meas, mdl.stim_opts, 1);
fmdl.stimulation = st;
fmdl.meas_select = ms;
fmdl.normalize_measurements = 0;
end

function a = polyarea_signed(xy)
x = xy(:, 1); y = xy(:, 2);
a = 0.5 * sum(x .* circshift(y, -1) - circshift(x, -1) .* y);
end
