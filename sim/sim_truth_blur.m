function [g, tvb, K] = sim_truth_blur(tr, sigma, cfg)
%SIM_TRUTH_BLUR  True indices at the resolution of a reconstructor.
%   [g, tvb, K] = sim_truth_blur(tr, sigma, cfg)
%   tr    : truth struct from sim_truth (tv, anat, ops on the fine pixel grid)
%   sigma : Gaussian width in normalised image units. From the mean
%           half-max PSF radius r of a reconstructor: sigma = r / sqrt(2 ln 2).
%   The true tidal image and the true EELI-step image are blurred with the
%   same mass-preserving kernel, then the indices are recomputed with the
%   usual ROI rule. This separates the total bias g_res - g_true into
%     resolution bias  g_blur - g_true   (unavoidable at this PSF width)
%     model bias       g_res  - g_blur   (shape / belt mismatch, artefacts)
%   Caveat: the real PSF is not Gaussian or shift-invariant; this is a
%   first-order reference, not an exact one.
%
%   Author: Hoang Nhut Huynh

S  = cfg.sim;
in = tr.ops.inside;
x  = tr.ops.grid.xn(in);
y  = tr.ops.grid.yn(in);
K  = exp(-((x - x').^2 + (y - y').^2) / (2 * sigma^2));   % nIn x nIn
K  = K ./ sum(K, 1);                                       % keep each pixel's mass
tvb = K * tr.tv;
g   = idx_from_tv(tvb, tr.ops, cfg);
eb  = K * (S.sigma_lung * S.eeli * (tr.anat.ue .* tr.anat.lung));
g.dEELI_rel = sum(eb) / g.TVglob;
end
