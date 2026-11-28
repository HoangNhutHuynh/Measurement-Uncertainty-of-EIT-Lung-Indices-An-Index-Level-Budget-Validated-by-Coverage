function st = sim_states(fmdl, cfg, theta_deg)
%SIM_STATES  Three noise-free states: end-exp (A), end-insp (A), end-exp (B).
%   Cheaper than sim_recording when breath detection is not under test
%   (E6, and the model-error ensemble of E1).
%   theta_deg : belt rotation of the anatomy (default 0); the truth is
%               always computed at theta = 0, as in sim_recording.
%
%   Author: Hoang Nhut Huynh

if nargin < 3, theta_deg = 0; end
S = cfg.sim;
[an, sig0] = sim_element_anatomy(fmdl, cfg, theta_deg);
img = mk_image(fmdl, sig0);
v = fwd_solve(img); st.v_exp = v.meas;
img.elem_data = sig0 - S.sigma_lung * S.tidal * (an.w .* an.lung);
v = fwd_solve(img); st.v_ins = v.meas;
img.elem_data = sig0 - S.sigma_lung * S.eeli * (an.ue .* an.lung);
v = fwd_solve(img); st.v_expB = v.meas;
st.truth = sim_truth(fmdl, cfg, 1);
end
