function T = idx_breath_table(D, ops, cfg, fs)
%IDX_BREATH_TABLE  Breath frames of a whole recording (single segment).
%   T.ins, T.exp : end-insp / end-exp frames,  T.s : global signal,  T.n
%
%   Author: Hoang Nhut Huynh

T.s  = sum(ops.A, 1) * D;
b    = idx_breaths(T.s, fs, cfg);
T.ins = b.ins;
T.exp = b.exp;
T.n   = numel(b.ins);
T.Tb  = b.Tb;
if T.n < 3
    warning('IdxUQ:breaths', 'Only %d breaths detected - check cfg.breath and the sign.', T.n);
end
end
