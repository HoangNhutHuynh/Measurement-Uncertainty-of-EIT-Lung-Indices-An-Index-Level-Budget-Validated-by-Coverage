function [g, br, aux] = idx_from_frames(D, ops, cfg, seg, fs)
%IDX_FROM_FRAMES  Indices from a difference-data recording.
%   [g, br, aux] = idx_from_frames(D, ops, cfg, seg, fs)
%   D   : M x T difference data (frames minus reference)
%   seg : 1 x T labels, 0 = ignore, 1 = segment A, 2 = segment B
%         GI, CoV, RL, TVglob use segment A; dEELI_rel compares B with A:
%         dEELI_rel = (mean EELI_B - mean EELI_A) / TVglob_A,
%         EELI = sum over thorax pixels of the end-expiratory image.
%
%   Author: Hoang Nhut Huynh

s = sum(ops.A, 1) * D;          % global impedance signal
ins = zeros(1,0); ex = zeros(1,0); lab = zeros(1,0);
for L = 1:2
    idx = find(seg == L);
    if numel(idx) < 4, continue; end
    b = idx_breaths(s(idx), fs, cfg);
    ins = [ins, idx(b.ins)];                 %#ok<AGROW>
    ex  = [ex,  idx(b.exp)];                 %#ok<AGROW>
    lab = [lab, L * ones(1, numel(b.ins))];  %#ok<AGROW>
end
br = struct('ins', ins, 'exp', ex, 'lab', lab);

inA = lab == 1;
inB = lab == 2;
if ~any(inA)
    g = idx_nan();
    aux = struct('tv', [], 'roi', [], 'nA', 0, 'nB', 0);
    return
end
Xi = ops.A * D(:, ins);
Xe = ops.A * D(:, ex);
tv = mean(Xi(:, inA) - Xe(:, inA), 2);
[g, aux] = idx_from_tv(tv, ops, cfg);
eeli = sum(Xe, 1);
if any(inB)
    g.dEELI_rel = (mean(eeli(inB)) - mean(eeli(inA))) / g.TVglob;
end
aux.nA = nnz(inA);
aux.nB = nnz(inB);
end
