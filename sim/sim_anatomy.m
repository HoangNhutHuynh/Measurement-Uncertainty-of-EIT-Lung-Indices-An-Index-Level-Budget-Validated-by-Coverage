function an = sim_anatomy(xn, yn, sz, cfg, theta_deg)
%SIM_ANATOMY  Analytic thorax anatomy evaluated at normalised points.
%   an = sim_anatomy(xn, yn, sz, cfg, theta_deg)
%   xn, yn    : normalised coordinates in the thorax bounding box
%   sz        : physical bounding-box size [width height] (rotation is done
%               in physical units so the thorax aspect ratio is respected)
%   theta_deg : rotation of the anatomy relative to the electrode belt
%               (0 = nominal). Truth is always computed with theta = 0.
%   Output (column vectors): u, v (anatomical coords), lung, heart (logical),
%   w (regional ventilation weight), ue (spatial pattern of the EELI step).
%
%   Author: Hoang Nhut Huynh

S = cfg.sim; A = S.anat;
xn = xn(:); yn = yn(:);
if theta_deg ~= 0
    px = (xn - 0.5) * sz(1); py = (yn - 0.5) * sz(2);
    c = cosd(theta_deg); s = sind(theta_deg);
    qx =  c * px + s * py;                     % inverse rotation of the
    qy = -s * px + c * py;                     % sampling points
    xn = qx / sz(1) + 0.5; yn = qy / sz(2) + 0.5;
end
[u, v] = idx_anat_coords(xn, yn, cfg);

inE   = @(c, r) ((u - c(1)) / r(1)).^2 + ((v - c(2)) / r(2)).^2 <= 1;
heart = inE(A.heart_c, A.heart_r);
lungR = inE(A.lung_c, A.lung_r);
lungL = inE([1 - A.lung_c(1), A.lung_c(2)], A.lung_r);
lung  = (lungR | lungL) & ~heart;
lungL = lungL & ~heart;

% smooth random patchiness from its own stream (independent of cfg.seed)
rs = RandStream('mt19937ar', 'Seed', S.patch_seed);
K  = S.patch_n;
uk = rand(rs, K, 1); vk = rand(rs, K, 1); ak = randn(rs, K, 1);
f  = zeros(size(u));
for k = 1:K
    f = f + ak(k) * exp(-((u - uk(k)).^2 + (v - vk(k)).^2) / (2 * S.patch_len^2));
end
f = f / sqrt(K);

w = max(0.1, 1 + S.vd_grad * (v - 0.5)) .* exp(S.patch_sd * f);
w(lungL) = w(lungL) * S.left_factor;
ue = max(0, 1 + S.eeli_grad * (v - 0.5));

an = struct('u', u, 'v', v, 'lung', lung, 'heart', heart, 'w', w, 'ue', ue);
end
