function [sd_ch, Gn] = sim_noise_model(dv_tidal, cfg, snr_db)
%SIM_NOISE_MODEL  Per-channel Gaussian noise for a given tidal SNR.
%   SNR is defined against the RMS of one tidal difference vector.
%   cfg.sim.noise_hetero > 0 gives channel-dependent noise levels (log-normal
%   factors from a fixed stream), so that an estimated covariance matters.
%
%   Author: Hoang Nhut Huynh

M  = numel(dv_tidal);
s0 = sqrt(mean(dv_tidal(:).^2)) / 10^(snr_db / 20);
rs = RandStream('mt19937ar', 'Seed', cfg.sim.noise_seed);
sd_ch = s0 * exp(cfg.sim.noise_hetero * randn(rs, M, 1));
Gn = diag(sd_ch.^2);
end
