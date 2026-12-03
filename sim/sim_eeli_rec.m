function d = sim_eeli_rec(fmdl, cfg, theta_deg, ops)
%SIM_EELI_REC  Noise-free dEELI_rel through the recording path.
%   d = sim_eeli_rec(fmdl, cfg, theta_deg, ops)   ops: cell of reconstructors
%   d(k) is dEELI_rel of reconstructor k from a noise-free sim_recording
%   with breath detection (idx_from_frames), i.e. the estimator that the
%   test cases and the real data use. idx_from_states takes three exact
%   states instead; frame sampling and breath picking shift dEELI_rel by a
%   fraction of s_err, so ensemble terms from the states were not matched
%   to the tested estimator (pre-submission review 2026-12-01, P0-02).
%   GI, CoV and RL agree between the two paths and stay on sim_states.
%   The global random stream is restored, so callers draw the same noise
%   as before this function existed.
%
%   Author: Hoang Nhut Huynh

s = rng;
rec = sim_recording(fmdl, cfg, theta_deg);
rng(s);
D = rec.V - rec.vh;
d = nan(1, numel(ops));
for k = 1:numel(ops)
    g = idx_from_frames(D, ops{k}, cfg, rec.seg, rec.fs);
    d(k) = g.dEELI_rel;
end
end
