function rec = sim_recording(fmdl, cfg, theta_deg)
%SIM_RECORDING  Noise-free time series: static segment, segment A, segment B.
%   rec = sim_recording(fmdl, cfg, theta_deg)
%   static : n_static frames at the reference state (for noise estimation)
%   A      : n_breaths_A raised-cosine breaths
%   B      : n_breaths_B breaths after an end-expiratory (EELI) step
%   Every frame is a full nonlinear fwd_solve on fmdl.
%   rec.V (M x T), rec.vh (M x 1 reference), rec.seg (1 x T: 0/1/2),
%   rec.peak_frame (an end-inspiration frame of segment A), rec.truth.
%
%   Author: Hoang Nhut Huynh

S = cfg.sim;
[an, sig0] = sim_element_anatomy(fmdl, cfg, theta_deg);
tid = S.sigma_lung * S.tidal * (an.w .* an.lung);
stp = S.sigma_lung * S.eeli  * (an.ue .* an.lung);

nb   = round(60 / S.rr * S.fs);
wave = 0.5 * (1 - cos(2 * pi * (0:nb-1) / nb));
nA = S.n_breaths_A; nB = S.n_breaths_B;
amp = max(0.2, 1 + S.vt_jitter * randn(nA + nB, 1));

T = S.n_static + (nA + nB) * nb;
seg = zeros(1, T); a_t = zeros(1, T); s_t = zeros(1, T);
for b = 1:nA + nB
    idx = S.n_static + (b - 1) * nb + (1:nb);
    seg(idx) = 1 + (b > nA);
    a_t(idx) = amp(b) * wave;
    s_t(idx) = (b > nA);
end

img = mk_image(fmdl, sig0);
v   = fwd_solve(img);
vh  = v.meas;
V   = zeros(numel(vh), T);
V(:, 1:S.n_static) = repmat(vh, 1, S.n_static);
for t = S.n_static + 1:T
    img.elem_data = sig0 - a_t(t) * tid - s_t(t) * stp;
    v = fwd_solve(img);
    V(:, t) = v.meas;
end

rec.V = V; rec.vh = vh; rec.seg = seg; rec.fs = S.fs;
rec.peak_frame = S.n_static + floor(nb / 2) + 1;
rec.truth = sim_truth(fmdl, cfg, mean(amp(1:nA)));
end
