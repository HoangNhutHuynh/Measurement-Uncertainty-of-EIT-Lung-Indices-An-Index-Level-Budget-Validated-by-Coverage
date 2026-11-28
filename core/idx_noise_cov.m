function Gn = idx_noise_cov(D, method, shrink, lab)
%IDX_NOISE_COV  Measurement-noise covariance (M x M) estimated from data.
%   Gn = idx_noise_cov(D, method, shrink, lab)
%   D      : M x T frames (difference data or raw voltages)
%   method : 'static'   - frames with lab > 0 contain no physiological change
%                         (e.g. simulated static segment, breath hold);
%                         the mean of each label group is removed.
%            '2nd_diff' - second differences d(t+1)-2d(t)+d(t-1) over
%                         triples with the same non-zero label, divided by 6
%                         (exact for white noise; slow physiology is largely
%                         removed, cardiac activity is partly kept).
%   shrink : weight of the diagonal target, Gn = (1-a)*S + a*diag(S)
%   lab    : 1 x T labels (default: all ones)
%
%   Author: Hoang Nhut Huynh

T = size(D, 2);
if nargin < 4 || isempty(lab), lab = ones(1, T); end
lab = lab(:)';
M = size(D, 1);
S = zeros(M);
n = 0;
switch lower(method)
    case 'static'
        for L = unique(lab(lab > 0))
            Z = D(:, lab == L);
            Z = Z - mean(Z, 2);
            S = S + Z * Z';
            n = n + size(Z, 2) - 1;
        end
        S = S / max(n, 1);
    case '2nd_diff'
        c = find(lab(1:end-2) > 0 & lab(1:end-2) == lab(2:end-1) & ...
                 lab(2:end-1) == lab(3:end)) + 1;
        Z = D(:, c+1) - 2 * D(:, c) + D(:, c-1);
        S = (Z * Z') / (6 * max(numel(c), 1));
    otherwise
        error('IdxUQ:noisecov', 'Unknown noise covariance method "%s".', method);
end
Gn = (1 - shrink) * S + shrink * diag(diag(S));
Gn = (Gn + Gn') / 2;
end
