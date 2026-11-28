function [g, aux] = idx_from_tv(tv, ops, cfg)
%IDX_FROM_TV  GI, CoV and RL from a tidal-variation pixel image.
%   [g, aux] = idx_from_tv(tv, ops, cfg)
%   tv  : nIn x 1 tidal variation (end-insp minus end-exp), impedance sign
%   ops : needs ops.u, ops.v (anatomical coordinates of the pixels)
%
%   Definitions [M] - check against Zhao 2009 / Frerichs 2017 (TREND) before
%   printing them in a manuscript:
%     ROI  = pixels with tv >= cfg.index.roi_frac * max(tv)   (functional)
%     GI   = sum_roi |tv - median_roi(tv)| / sum_roi tv
%     CoV  = 100 * sum_roi v*tv / sum_roi tv       (0 = ventral, 100 = dorsal)
%     RL   = sum_roi(right) tv / sum_roi tv        (fraction in patient-right half)
%     TVglob = sum over all inside pixels of tv
%
%   Author: Hoang Nhut Huynh

tv = tv(:);
g  = idx_nan();
g.TVglob = sum(tv);
mx = max(tv);
if ~(mx > 0)
    aux = struct('tv', tv, 'roi', false(size(tv)));
    return
end
roi = tv >= cfg.index.roi_frac * mx;
t   = tv(roi);
S   = sum(t);
g.GI  = sum(abs(t - median(t))) / S;
g.CoV = 100 * sum(ops.v(roi) .* t) / S;
g.RL  = sum(t .* (ops.u(roi) < 0.5)) / S;
aux = struct('tv', tv, 'roi', roi);
end
