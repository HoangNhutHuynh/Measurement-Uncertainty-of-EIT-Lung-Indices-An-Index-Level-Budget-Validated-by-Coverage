function [CL, OD, Pcross, roi] = idx_costa(C, peep, frac, fit)
%IDX_COSTA  Cumulative collapse and overdistension (Costa-type) per PEEP step.
%   [CL, OD, Pcross, roi] = idx_costa(C, peep, frac, fit)
%   C    : nPix x K pixel compliance (TV / driving pressure) at each step
%   peep : 1 x K PEEP values (any order)
%   frac : ROI = pixels with max compliance >= frac * max over pixels
%   For pixel i with best compliance Cmax_i at PEEP Pbest_i:
%     CL(k) = 100 * sum_{i: P_k < Pbest_i} (Cmax_i - C_ik) / sum_i Cmax_i
%     OD(k) = 100 * sum_{i: P_k > Pbest_i} (Cmax_i - C_ik) / sum_i Cmax_i
%   Pcross: PEEP where CL and OD cross (linear interpolation).
%   fit  : smoothing of each pixel's compliance curve across PEEP before
%          Cmax / Pbest are taken (default 'none'):
%          'poly2', 'poly3' - least-squares polynomial in PEEP (per pixel)
%          'movmean3'       - 3-point moving mean along sorted PEEP
%          Taking the max of noisy values biases Cmax upwards and inflates
%          CL and OD; a smooth fit trades that noise bias for model bias.
%   [M] Check against Costa et al. 2009 before using in a manuscript.
%
%   Author: Hoang Nhut Huynh

peep = peep(:)';
K = numel(peep);
if nargin < 4 || isempty(fit), fit = 'none'; end
C = smooth_curves(C, peep, fit);
[Cmax, kb] = max(C, [], 2);
Pb  = reshape(peep(kb), [], 1);
roi = Cmax >= frac * max(Cmax) & Cmax > 0;
den = sum(Cmax(roi));
CL = nan(1, K); OD = nan(1, K); Pcross = NaN;
if ~(den > 0), return; end
for k = 1:K
    loss = (Cmax - C(:, k)) .* roi;
    CL(k) = 100 * sum(loss(peep(k) < Pb)) / den;
    OD(k) = 100 * sum(loss(peep(k) > Pb)) / den;
end
[ps, o] = sort(peep);
d = CL(o) - OD(o);                 % > 0 at low PEEP, < 0 at high PEEP
j = find(d(1:end-1) >= 0 & d(2:end) < 0, 1);
if ~isempty(j)
    Pcross = ps(j) + d(j) * (ps(j+1) - ps(j)) / (d(j) - d(j+1));
end
end

function C = smooth_curves(C, peep, fit)
switch fit
    case 'none'
    case {'poly2', 'poly3'}
        d = str2double(fit(end));
        t = (peep(:) - mean(peep)) / std(peep);          % well-conditioned basis
        V = t .^ (0:d);                                    % K x (d+1)
        H = V * ((V' * V) \ V');                          % K x K hat matrix
        C = C * H';                                        % fitted curves
    case 'movmean3'
        [~, o] = sort(peep);
        C(:, o) = movmean(C(:, o), 3, 2);
    otherwise
        error('IdxUQ:costafit', 'Unknown Costa fit "%s".', fit);
end
end
