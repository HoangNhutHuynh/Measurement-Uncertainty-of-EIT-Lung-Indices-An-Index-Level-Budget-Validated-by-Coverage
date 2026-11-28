function b = idx_breaths(s, fs, cfg)
%IDX_BREATHS  End-inspiration / end-expiration frames of a global signal.
%   b = idx_breaths(s, fs, cfg)
%   s   : 1 x T global impedance signal, inspiration = upward
%   b.ins, b.exp : frame indices (end-expiration precedes its inspiration)
%   b.Tb : dominant breathing period in frames
%   Toolbox-free (no findpeaks). Settings: cfg.breath.*
%
%   Author: Hoang Nhut Huynh

s = s(:)';
T = numel(s);
b = struct('ins', zeros(1,0), 'exp', zeros(1,0), 'Tb', NaN);
if T < 4 || all(s == s(1)), return; end

% dominant period from the spectrum
x  = s - mean(s);
nf = 2^nextpow2(8*T);
F  = abs(fft(x, nf));
f  = (0:nf-1) * fs / nf;
band = f >= cfg.breath.band_hz(1) & f <= min(cfg.breath.band_hz(2), fs/2);
if ~any(band), return; end
F(~band) = 0;
[~, k] = max(F);
Tb = fs / f(k);
b.Tb = Tb;

ss   = movmean(s, max(1, round(cfg.breath.smooth_frac * Tb)));
cand = find(ss(2:end-1) > ss(1:end-2) & ss(2:end-1) >= ss(3:end)) + 1;
mind = max(2, round(cfg.breath.min_dist_frac * Tb));

% greedy peak selection: tallest first, enforce minimum distance
[~, o] = sort(ss(cand), 'descend');
taken = zeros(1,0);
for j = o
    if all(abs(cand(j) - taken) >= mind)
        taken(end+1) = cand(j); %#ok<AGROW>
    end
end
pk = sort(taken);

ins = zeros(1,0); ex = zeros(1,0); prev = 1;
for p = pk
    [~, j] = min(ss(prev:p));
    e = prev + j - 1;
    if e < p
        ins(end+1) = p; ex(end+1) = e; %#ok<AGROW>
    end
    prev = p;
end
if isempty(ins), return; end

amp = ss(ins) - ss(ex);
ok  = amp >= cfg.breath.min_amp_frac * median(amp);
b.ins = ins(ok);
b.exp = ex(ok);
end
