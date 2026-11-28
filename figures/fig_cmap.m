function m = fig_cmap(kind, n)
%FIG_CMAP  Colour maps without toolboxes.
%   'div' : blue - white - vermillion (signed errors, symmetric limits)
%   'seq' : dark red - orange - pale yellow (coverage, low = salient)
%   Author: Hoang Nhut Huynh
if nargin < 2, n = 256; end
switch kind
    case 'div', k = [0.13 0.40 0.67; 1 1 1; 0.80 0.25 0.05];   x = [0 0.5 1];
    case 'seq', k = [0.40 0.00 0.05; 0.85 0.30 0.08; 0.98 0.80 0.45; 1 1 0.90]; x = [0 0.35 0.7 1];
    otherwise, error('fig_cmap: unknown kind %s', kind);
end
t = linspace(0, 1, n)';
m = [interp1(x, k(:, 1), t), interp1(x, k(:, 2), t), interp1(x, k(:, 3), t)];
end
