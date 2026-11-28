function fig1_framework()
%FIG1_FRAMEWORK  Schematic of the index-level uncertainty framework.
%   Three columns: reconstruction -> error sources of an index -> index
%   intervals, with the validation layer underneath. Pure drawing (no
%   data); every box is one call of box() below, so text and layout stay
%   editable here.
%   Revision 2026-11-23 (review M10, m1): Elsevier full width (190 mm),
%   every text >= 7.5 pt; lines with mathematics use the LaTeX interpreter
%   (TeX symbols in Arial were exported at about 5 pt); notation as in the
%   text (s_n, s_err, s_rms, k-bar, GREIT).
%
%   Author: Hoang Nhut Huynh

S = figstyle();
W = 10 * S.w2; H = 76;                              % millimetres
fh = fig_new(S.w2, H / 10);
ax = axes(fh, 'Position', [0 0 1 1]); hold(ax, 'on'); axis(ax, 'off');
set(ax, 'XLim', [0 W], 'YLim', [0 H]);
cA = [0.93 0.95 0.98]; cB = [0.99 0.95 0.88]; cC = [0.92 0.96 0.93]; cV = [0.96 0.96 0.96];
xa = 4; xb = 67; xc = 130; bw = 57; bh = 12;

% ---- column headers ---------------------------------------------------------
hdr = {'Reconstruction', 'Error sources of an index', 'Index intervals'};
xh = [xa xb xc];
for k = 1:3
    text(ax, xh(k), H - 2, hdr{k}, 'FontName', S.font, 'FontSize', S.fsl, 'FontWeight', 'bold', ...
        'VerticalAlignment', 'top');
end

% ---- A: reconstruction --------------------------------------------------------
yA = [55 41 27];
box(ax, xa, yA(1), bw, bh, cA, {'Boundary voltages \DeltaV', '208 adjacent measurements, 16 electrodes'});
box(ax, xa, yA(2), bw, bh, cA, {'Linear reconstructor A', 'Gauss-Newton (3 priors), GREIT'});
box(ax, xa, yA(3), bw, bh, cA, {'Indices g', 'GI, CoV, RL, $\Delta$EELI$_{\rm rel}$, CL, OD, $P_{\rm cross}$'});
arrow(ax, xa + bw/2, yA(1), xa + bw/2, yA(2) + bh); arrow(ax, xa + bw/2, yA(2), xa + bw/2, yA(3) + bh);

% ---- B: error sources -----------------------------------------------------------
box(ax, xb, yA(1), bw, bh, cB, {'Measurement noise', 'Monte Carlo with estimated $\Sigma \rightarrow s_n$'});
box(ax, xb, yA(2), bw, bh, cB, {'Resolution', 'GI target: index of the blurred truth'});
box(ax, xb, yA(3), bw, bh, cB, {'Model error (prior ensemble)', ...
    '$m, \theta \rightarrow b_{\rm mod},\ s_{\rm err},\ s_{\rm rms}$'});
ym = yA(3) + bh/2;
arrow(ax, xa + bw, ym, xb, ym);
arrow(ax, xa + bw, ym, xb, yA(2) + bh/2); arrow(ax, xa + bw, ym, xb, yA(1) + bh/2);

% ---- C: intervals -----------------------------------------------------------------
L = {'noise:  $\hat g \pm z\,s_n$', ...
     'mod:  $\hat g \pm z\sqrt{s_n^2+s_{\rm rms}^2}$', ...
     'shift:  $(\hat g-b_{\rm mod}) \pm z\sqrt{s_n^2+s_{\rm err}^2}$', ...
     'hybrid:  shift; mod for $\Delta$EELI$_{\rm rel}$', ...
     'within subject:', ...
     '$\Delta/\bar k \pm z\sqrt{(s_{n,12}/\bar k)^2+(\Delta s_k/\bar k^2)^2+s_{\rm res}^2}$'};
box(ax, xc, yA(3), bw, yA(1) + bh - yA(3), cC, {});
for k = 1:numel(L)
    fs = S.fs + 0.5; if k == numel(L), fs = S.fs; end
    text(ax, xc + 2, yA(1) + bh - 1.5 - (k - 1) * 6.2, L{k}, 'Interpreter', 'latex', ...
        'FontSize', fs, 'VerticalAlignment', 'top');
end
arrow(ax, xb + bw, yA(2) + bh/2, xc, yA(2) + bh/2);

% ---- validation layer ---------------------------------------------------------------
vw = (W - 2 * xa - 6) / 2;
box(ax, xa, 3, vw, 18, cV, {'Simulation', ...
    'prior-averaged coverage on independent test draws;', ...
    'eight linear reconstructors; four Costa curve fits'});
box(ax, xa + vw + 6, 3, vw, 18, cV, {'Porcine recordings', ...
    'noise check, pleural dose, PEEP trials;', ...
    'absolute and within-subject intervals'});
arrow(ax, xc + bw/2, yA(3), xc + bw/2, 21); arrow(ax, xb + bw/2, yA(3), xa + vw/2, 21);
fig_export(fh, 'fig1_framework');
end

% =========================================================================
function box(ax, x, y, w, h, col, txt)
%first line: bold title (TeX, Arial); other lines: LaTeX when they contain '$'
S = figstyle();
rectangle(ax, 'Position', [x y w h], 'Curvature', 0.08, 'FaceColor', col, ...
    'EdgeColor', [0.45 0.45 0.45], 'LineWidth', 0.5);
for k = 1:numel(txt)
    yk = y + h - 1.6 - (k - 1) * 4.2;
    if k == 1
        text(ax, x + 2, yk, txt{k}, 'Interpreter', 'tex', 'FontName', S.font, ...
            'FontSize', S.fsl, 'FontWeight', 'bold', 'VerticalAlignment', 'top');
    elseif contains(txt{k}, '$')
        text(ax, x + 2, yk, txt{k}, 'Interpreter', 'latex', 'FontSize', S.fs + 0.5, ...
            'VerticalAlignment', 'top');
    else
        text(ax, x + 2, yk, txt{k}, 'Interpreter', 'none', 'FontName', S.font, ...
            'FontSize', S.fs, 'VerticalAlignment', 'top');
    end
end
end

function arrow(ax, x1, y1, x2, y2)
plot(ax, [x1 x2], [y1 y2], '-', 'Color', [0.3 0.3 0.3], 'LineWidth', 0.6);
v = [x2 - x1, y2 - y1]; v = v / norm(v); n = [-v(2) v(1)]; a = 1.6;
p = [x2 y2; x2 - a * v(1) + 0.6 * n(1), y2 - a * v(2) + 0.6 * n(2); ...
     x2 - a * v(1) - 0.6 * n(1), y2 - a * v(2) - 0.6 * n(2)];
patch(ax, p(:, 1), p(:, 2), [0.3 0.3 0.3], 'EdgeColor', 'none');
end
