function ops = idx_make_ops(spec, fmdl, cfg)
%IDX_MAKE_OPS  Linear reconstruction operator in pixel space.
%   ops = idx_make_ops(spec, fmdl, cfg)
%   spec : 'GN_laplace@<lambda>' | 'GN_noser@<lambda>' | 'GN_tikhonov@<lambda>'
%          | 'GREIT@<noise figure>' (3-D models only: mk_GREIT_model in
%          EIDORS 3.12 needs electrode z-coordinates, so it fails on 2-D meshes)
%          | 'GREIT2D@<lambda>' GREIT-type linear reconstructor built here on
%          the 2-D mesh (Adler et al. 2009 idea): training targets = small
%          discs (radius cfg.recon.greit_rt) at n_train random positions,
%          data y = J*t, desired image = mass-preserving Gaussian blob of
%          width cfg.recon.greit_sigma on the pixel grid;
%          R = D*Y' * (Y*Y' + lambda*mean(diag(Y*Y'))*I)^-1.
%          Linear, so it plugs into all UQ code like the GN operators.
%          lambda is dimensionless: the EIDORS hyperparameter is set to
%          lambda*sqrt(trace(J'J)/trace(RtR)) so that the same number means
%          the same relative regularisation on every mesh / electrode count.
%
%   The reconstruction matrix is read out of the EIDORS solver itself by
%   probing inv_solve with unit data vectors, so the baselines are exactly
%   the EIDORS implementations.
%
%   ops.A      (nIn x M) pixel image = ops.A * dv  (impedance sign applied)
%   ops.inside (npix^2 x 1) pixels inside the thorax
%   ops.u,ops.v anatomical coordinates of inside pixels
%   ops.J      (M x nE) Jacobian of fmdl at sigma = 1
%
%   Author: Hoang Nhut Huynh

[kind, par] = idx_parse_spec(spec);
img1 = mk_image(fmdl, 1);
vh   = fwd_solve(img1);
M    = numel(vh.meas);
J    = calc_jacobian(img1);

switch kind
    case {'GN_laplace', 'GN_noser', 'GN_tikhonov'}
        imdl = struct('type', 'inv_model', 'name', spec, 'fwd_model', fmdl, ...
                      'reconst_type', 'difference');
        imdl.jacobian_bkgnd.value = 1;
        imdl.solve = @inv_solve_diff_GN_one_step;
        switch kind
            case 'GN_laplace',  imdl.RtR_prior = @prior_laplace;
            case 'GN_noser',    imdl.RtR_prior = @prior_noser;
            case 'GN_tikhonov', imdl.RtR_prior = @prior_tikhonov;
        end
        RtR = calc_RtR_prior(imdl);
        s   = sum(J(:).^2) / full(sum(diag(RtR)));
        imdl.hyperparameter.value = par * sqrt(s);
    case 'GREIT2D'
        ops = greit2d(par, fmdl, cfg, J, M, spec);
        return
    case 'GREIT'
        if size(fmdl.nodes, 2) < 3
            error('IdxUQ:greit2d', ['GREIT: mk_GREIT_model (EIDORS 3.12) works on 3-D models only. ', ...
                'Remove ''%s'' from cfg.recon.methods for 2-D meshes.'], spec);
        end
        opt  = struct('imgsz', [cfg.grid.npix cfg.grid.npix], 'noise_figure', par);
        imdl = mk_GREIT_model(img1, 0.2, [], opt);
    otherwise
        error('IdxUQ:spec', 'Unknown method "%s".', spec);
end

img = inv_solve(imdl, zeros(M, 1), eye(M));
RM  = img.elem_data;                          % nE_rec x M
rmdl = img.fwd_model;
if size(RM, 1) ~= size(rmdl.elems, 1) && isfield(imdl, 'rec_model')
    rmdl = imdl.rec_model;
end
if size(RM, 1) ~= size(rmdl.elems, 1)
    error('IdxUQ:RM', ['%s: cannot match %d image values to a mesh. ', ...
        'Check what inv_solve returns for this solver.'], spec, size(RM, 1));
end

bb = [min(fmdl.nodes(:, 1:2), [], 1); max(fmdl.nodes(:, 1:2), [], 1)];
Gf = idx_grid_map(fmdl, cfg.grid.npix, bb);
Gr = idx_grid_map(rmdl, cfg.grid.npix, bb);
inside = Gf.inside & Gr.inside;

ops.A      = full(cfg.recon.sign * (Gr.P(inside, :) * RM));
ops.sign   = cfg.recon.sign;
ops.inside = inside;
ops.grid   = Gf;
[ops.u, ops.v] = idx_anat_coords(Gf.xn(inside), Gf.yn(inside), cfg);
ops.M      = M;
ops.J      = J;
ops.fmdl   = fmdl;
ops.imdl   = imdl;
ops.name   = spec;
end

function ops = greit2d(lambda, fmdl, cfg, J, M, spec)
% GREIT-type reconstructor on the pixel grid of the 2-D mesh
nd = fmdl.nodes(:, 1:2); el = fmdl.elems;
bb = [min(nd, [], 1); max(nd, [], 1)]; sz = bb(2, :) - bb(1, :);
Gf = idx_grid_map(fmdl, cfg.grid.npix, bb);
inside = Gf.inside;
xp = Gf.xn(inside); yp = Gf.yn(inside);
ce = ((nd(el(:,1), :) + nd(el(:,2), :) + nd(el(:,3), :)) / 3 - bb(1, :)) ./ sz;
v1 = nd(el(:,2), :) - nd(el(:,1), :); v2 = nd(el(:,3), :) - nd(el(:,1), :);
ar = abs(v1(:,1) .* v2(:,2) - v1(:,2) .* v2(:,1)) / 2 / prod(sz);   % normalised area
rs = RandStream('mt19937ar', 'Seed', cfg.recon.greit_seed);
nT = cfg.recon.greit_ntrain;
cdf = cumsum(ar) / sum(ar);
ck = ce(arrayfun(@(u) find(cdf >= u, 1), rand(rs, nT, 1)), :);       % area-uniform centres
rt = cfg.recon.greit_rt; sd = cfg.recon.greit_sigma;
nE = size(el, 1); nI = numel(xp);
Tt = sparse(nE, nT); Dd = zeros(nI, nT);
pixA = 1 / cfg.grid.npix^2;
for k = 1:nT
    in = (ce(:,1) - ck(k,1)).^2 + (ce(:,2) - ck(k,2)).^2 <= rt^2;
    if ~any(in), [~, in] = min((ce(:,1) - ck(k,1)).^2 + (ce(:,2) - ck(k,2)).^2); end
    Tt(in, k) = 1;
    g = exp(-((xp - ck(k,1)).^2 + (yp - ck(k,2)).^2) / (2 * sd^2));
    Dd(:, k) = g / (sum(g) * pixA) * sum(ar(in));                     % same mass as the target
end
Y  = J * Tt;                                       % M x nT
YY = Y * Y';
Rm = (Dd * Y') / (YY + lambda * mean(diag(YY)) * eye(M));
ops.A      = full(cfg.recon.sign * Rm);
ops.sign   = cfg.recon.sign;
ops.inside = inside;
ops.grid   = Gf;
[ops.u, ops.v] = idx_anat_coords(xp, yp, cfg);
ops.M      = M;
ops.J      = J;
ops.fmdl   = fmdl;
ops.imdl   = struct('name', spec, 'lambda', lambda, 'n_train', nT);
ops.name   = spec;
end

function [kind, par] = idx_parse_spec(spec)
k = strfind(spec, '@');
if isempty(k), error('IdxUQ:spec', 'Method spec needs "@value": %s', spec); end
kind = spec(1:k(1)-1);
par  = str2double(spec(k(1)+1:end));
end
