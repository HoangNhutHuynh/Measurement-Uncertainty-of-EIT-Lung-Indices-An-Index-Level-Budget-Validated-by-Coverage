function U = idx_uncertainty(D, ops, cfg, seg, fs, Gn)
%IDX_UNCERTAINTY  Point estimate and predicted SD of every index.
%   U = idx_uncertainty(D, ops, cfg, seg, fs, Gn)
%   Two ways to propagate the measurement noise Gn (M x M, per frame):
%   'mc'    : parametric perturbation - add N(0,Gn) noise to every frame,
%             redo breath detection, ROI and indices (handles the median,
%             thresholds and breath picking).
%   'delta' : first-order propagation through the linear map ops.A with
%             analytic index gradients; ROI and breath frames held fixed.
%   Comparing the two shows how much the non-smooth parts (ROI threshold,
%   median, breath picking) add to the uncertainty.
%   Note: this is the frequentist spread of the estimator under noise.
%   Resolution / model-mismatch bias is NOT included; E1 measures it.
%
%   U.point_bc : parametric-bootstrap bias-corrected estimate,
%                2*point - mean(MC samples). Removes the noise-induced bias of
%                non-linear indices (GI: noise adds apparent heterogeneity;
%                Costa: max over PEEP of noisy compliance). Equals U.point
%                when no MC samples are drawn.
%
%   Author: Hoang Nhut Huynh

[g0, br, aux] = idx_from_frames(D, ops, cfg, seg, fs);
U.names = idx_names();
U.point = idx_vec(g0);
U.br = br;
U.aux = aux;
ni = numel(U.point);
U.sd_mc = nan(1, ni);
U.sd_delta = nan(1, ni);
U.samples = [];
U.fail_frac = NaN;
U.point_bc = U.point;

if any(strcmp(cfg.uq.method, {'mc', 'both'}))
    L = idx_sqrtm(Gn);
    S = cfg.uq.n_mc;
    E = nan(S, ni);
    for s = 1:S
        E(s, :) = idx_vec(idx_from_frames(D + L * randn(size(D)), ops, cfg, seg, fs));
    end
    U.samples = E;
    U.sd_mc = std(E, 0, 1, 'omitnan');
    U.fail_frac = mean(isnan(E(:, 1)));
    U.point_bc = 2 * U.point - mean(E, 1, 'omitnan');
end
if any(strcmp(cfg.uq.method, {'delta', 'both'})) && ~isnan(U.point(1))
    U.sd_delta = delta_sd(g0, aux, ops, Gn);
end
if strcmp(cfg.uq.sd_source, 'mc'), U.sd = U.sd_mc; else, U.sd = U.sd_delta; end
end

function sd = delta_sd(g0, aux, ops, Gn)
tv = aux.tv; roi = aux.roi; nIn = numel(tv);
t = tv(roi); S = sum(t);
G = zeros(nIn, 3);
G(roi, 1) = (sign(t - median(t)) - g0.GI) / S;          % d median / d t ignored
G(roi, 2) = (100 * ops.v(roi) - g0.CoV) / S;
G(roi, 3) = (double(ops.u(roi) < 0.5) - g0.RL) / S;
W   = ops.A' * G;                                        % M x 3
cTV = 2 / aux.nA;                                        % tv = mean of nA (ins - exp)
v3  = cTV * sum(W .* (Gn * W), 1);
% dEELI_rel = N / Dn,  N = mean_B(e) - mean_A(e),  Dn = mean_A(i - e),
% e, i = global end-exp / end-insp values of one breath, var(e) = var(i) = q.
% N and Dn share mean_A(e):  cov(N, Dn) = var(mean_A(e)) = q / nA.
a = sum(ops.A, 1)';
q = a' * Gn * a;
vE = NaN;
if aux.nB > 0
    N  = g0.dEELI_rel * g0.TVglob;
    Dn = g0.TVglob;
    vN = q * (1/aux.nA + 1/aux.nB);
    vD = q * cTV;
    cND = q / aux.nA;
    vE = vN / Dn^2 + N^2 * vD / Dn^4 - 2 * N * cND / Dn^3;
end
sd = sqrt([v3, vE]);
end
