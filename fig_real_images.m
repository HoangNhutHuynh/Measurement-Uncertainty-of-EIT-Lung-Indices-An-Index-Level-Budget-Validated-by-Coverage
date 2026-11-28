function fig_real_images(cfg)
%FIG_REAL_IMAGES  Real-data image panels (pleural dose and PEEP trial), NOSER@1.
%   fig_real_images()            uses default_config()
%   Reconstructs with the reconstructor of E4 / E5 (cfg.e4.method,
%   cfg.e5.method) and the same reference frames and breath tables, so the
%   image sums reproduce the E4 / E5 numbers (printed for checking).
%   Rows:
%     1  gh_pleural_cavity: tidal image, air_in 0 ml | dEELI air 300 ml | dEELI fluid 300 ml
%     2  Dargaville g08-c003 (normal): tidal PEEP 0 | tidal PEEP 25 | dEELI 25 - 0
%     3  Dargaville g08-c017 (lavage): same
%   Tidal images: each normalised to its own maximum, shown on [-1 1] so
%   that negative pixels stay visible (first version clipped them at 0).
%   Colours: EIDORS Draeger maps (calc_colours 'draeger-tidal' for tidal,
%   'draeger-difference' for dEELI): black = no change, blue -> white =
%   impedance increase; tidal: magenta = negative; difference: orange ->
%   yellow = impedance decrease.
%   dEELI images: % of the reference global tidal variation per pixel
%   (the image sums to 100 * yG of E4 / 100 * EELI_rel of E5).
%   Display: ventral up, patient right on the viewer's left; open white
%   marker = electrode 1.
%   Writes figures/out/fig5_real_images.{pdf,svg,png} (600 dpi) and
%   figures/fig_real_images.mat (all image vectors + grid, for restyling
%   without reconstructing again).
%
%   Author: Hoang Nhut Huynh

if nargin < 1, cfg = default_config(); end
root = fileparts(mfilename('fullpath'));
odir = fullfile(root, 'figures'); if ~exist(odir, 'dir'), mkdir(odir); end
reg = data_registry();
P = struct('img', {}, 'kind', {}, 'label', {}, 'ops', {}, 'cfgd', {});

% ---- row 1: pleural air / fluid -----------------------------------------
ent = reg.gh_pleural_cavity;
[ops, cfgd] = idx_real_setup(ent, cfg, cfg.e4.method);
vh = mean(idx_load_frames(ent.ref_file, ent, ops.M), 2);
sn = {ent.series.name};
[dI0, dE0] = breaths(ent.series(1).files{ent.series(1).volumes == 0}, ent, ops, cfgd, vh);
tv0 = ops.A * mean(dI0 - dE0, 2); TG0 = sum(tv0);
P(end+1) = pan(tv0 / max(tv0), 'tv', 'air 0 ml: tidal', ops, cfgd);
for nm = {'air_in', 'fluid_in'}
    s = find(strcmp(sn, nm{1}), 1); vol = ent.series(s).volumes;
    [a0, e0] = breaths(ent.series(s).files{vol == 0}, ent, ops, cfgd, vh);
    [~, e3]  = breaths(ent.series(s).files{vol == max(vol)}, ent, ops, cfgd, vh);
    tg = mean(sum(ops.A * (a0 - e0), 1));                 % TVglob of this series at 0 ml
    d  = 100 * ops.A * (mean(e3, 2) - mean(e0, 2)) / tg;
    fprintf('%s %g ml: image sum / 100 = %.3f (E4 yG@%g)\n', nm{1}, max(vol), sum(d) / 100, max(vol));
    P(end+1) = pan(d, 'de', sprintf('%s %g ml: \\DeltaEELI', strrep(nm{1}, '_in', ''), max(vol)), ...
                   ops, cfgd); %#ok<AGROW>
end
fprintf('air 0 ml: TVglob %.4g\n', TG0);

% ---- rows 2-3: PEEP trial -------------------------------------------------
ent = reg.dargaville_icm2010;
[ops, cfgd] = idx_real_setup(ent, cfg, cfg.e5.method);
for f = [1 2]
    sg = ent.segments{f}; [~, fname] = fileparts(ent.files{f});
    V  = idx_load_frames(ent.files{f}, ent, ops.M);
    D  = V - mean(V(:, 1:min(cfg.e5.ref_frames, size(V, 2))), 2);
    T  = idx_breath_table(D, ops, cfgd, ent.fs);
    j1 = find(sg(:, 3) == 0 & sg(:, 4) == 1, 1); j2 = find(sg(:, 3) == 25 & sg(:, 4) == 1, 1);
    s1 = T.ins >= sg(j1, 1) & T.ins <= sg(j1, 2);
    s2 = T.ins >= sg(j2, 1) & T.ins <= sg(j2, 2);
    t1 = ops.A * mean(D(:, T.ins(s1)) - D(:, T.exp(s1)), 2);
    t2 = ops.A * mean(D(:, T.ins(s2)) - D(:, T.exp(s2)), 2);
    tg = mean(sum(ops.A, 1) * (D(:, T.ins(s1)) - D(:, T.exp(s1))));
    d  = 100 * ops.A * (mean(D(:, T.exp(s2)), 2) - mean(D(:, T.exp(s1)), 2)) / tg;
    fprintf('%s: dEELI image sum / 100 = %.3f (E5 EELIrel at PEEP 25, limb 1)\n', fname, sum(d) / 100);
    P(end+1) = pan(t1 / max(t1), 'tv', [fname ' PEEP 0: tidal'], ops, cfgd);  %#ok<AGROW>
    P(end+1) = pan(t2 / max(t2), 'tv', [fname ' PEEP 25: tidal'], ops, cfgd); %#ok<AGROW>
    P(end+1) = pan(d, 'de', [fname ' \DeltaEELI 25-0'], ops, cfgd);           %#ok<AGROW>
end

% ---- draw (IEEE double column, 181 mm) -----------------------------------
% Explanatory text belongs in the caption: the artwork keeps panel letters,
% column headers (rows 1-2), row labels and one orientation key.
fh = figure('Color', 'w', 'Units', 'centimeters', 'Position', [2 2 19.0 17.3]);   % Elsevier full width (review M10)
tl = tiledlayout(fh, 3, 3, 'TileSpacing', 'compact', 'Padding', 'compact');
cmT = draeger_cmap('draeger-tidal');        % EIDORS calc_colours, Draeger 2014
cmD = draeger_cmap('draeger-difference');
hdr = {'0 ml: tidal', 'air 300 ml: \DeltaEELI', 'fluid 300 ml: \DeltaEELI', ...
       'PEEP 0: tidal', 'PEEP 25: tidal', '\DeltaEELI 25-0'};
rlab = {'pleural (gh)', 'normal (g08-c003)', 'lavage (g08-c017)'};
for r = 1:3
    k = (r - 1) * 3 + (1:3);
    de = k(strcmp({P(k).kind}, 'de'));
    lim = max(cellfun(@(x) max(abs(x)), {P(de).img}));    % common scale per row
    for i = k
        ax = nexttile(tl, i);
        show(ax, P(i));
        % symmetric limits: negative tidal pixels stay visible (magenta)
        if strcmp(P(i).kind, 'tv'), colormap(ax, cmT); clim(ax, [-1 1]);
        else,                       colormap(ax, cmD); clim(ax, [-lim lim]); end
        text(ax, 0.0, 1.0, ['(' char('a' + i - 1) ')'], 'Units', 'normalized', ...
            'FontSize', 8.5, 'FontWeight', 'bold', 'VerticalAlignment', 'top');
        if r <= 2
            title(ax, hdr{i}, 'FontSize', 8.5, 'FontWeight', 'normal');
            ax.Title.Units = 'normalized'; ax.Title.Position(2) = 1.05;  % clear of electrode 1
        end
        if i == k(1)
            text(ax, -0.06, 0.5, rlab{r}, 'Units', 'normalized', 'Rotation', 90, ...
                'HorizontalAlignment', 'center', 'FontSize', 8.5);
        end
        if i == k(end)
            cb = colorbar(ax); cb.FontSize = 7.5;
            % Unicode Delta: TeX symbols were exported at about 5 pt (review M10)
            cb.Label.String = [char(916) 'EELI (% of TV_{glob} per pixel)']; cb.Label.FontSize = 7.5;
        end
        if i == 1
            % below the axes: inside, black text would sit on the black thorax
            text(ax, 0.0, -0.01, '\uparrow V  \leftarrow R', 'Units', 'normalized', ...
                'FontSize', 7.5, 'VerticalAlignment', 'top');
        end
        if i == 7
            cb = colorbar(ax); cb.Layout.Tile = 'south'; cb.FontSize = 7.5;
            cb.Label.String = 'tidal variation (normalised to image maximum)';
        end
    end
end
addpath(odir);                                   % figures/: house export (PDF, SVG, 600-dpi PNG)
fig_export(fh, 'fig5_real_images');              % -> figures/out
S = rmfield(P, {'ops', 'cfgd'});
for i = 1:numel(P)
    S(i).inside = P(i).ops.inside; S(i).gx = P(i).ops.grid.gx; S(i).gy = P(i).ops.grid.gy;
    S(i).elec = elec_xy(P(i).ops.fmdl);
end
save(fullfile(odir, 'fig_real_images.mat'), 'S', '-v7');
fprintf('fig_real_images: written to %s\n', odir);
end

% =========================================================================
function [dI, dE] = breaths(file, ent, ops, cfgd, vref)
D = idx_load_frames(file, ent, ops.M) - vref;
T = idx_breath_table(D, ops, cfgd, ent.fs);
dI = D(:, T.ins); dE = D(:, T.exp);
end

function p = pan(img, kind, label, ops, cfgd)
p = struct('img', img(:), 'kind', kind, 'label', label, 'ops', ops, 'cfgd', cfgd);
end

function show(ax, p)
ops = p.ops; n = ops.grid.npix;
im = nan(n * n, 1); im(ops.inside) = p.img; im = reshape(im, n, n);
h = imagesc(ax, ops.grid.gx, ops.grid.gy, im); set(h, 'AlphaData', ~isnan(im));
hold(ax, 'on'); axis(ax, 'image', 'off');
E = elec_xy(ops.fmdl);
plot(ax, E(:, 1), E(:, 2), '.', 'Color', [0.4 0.4 0.4], 'MarkerSize', 6);
plot(ax, E(1, 1), E(1, 2), 'o', 'MarkerFaceColor', 'w', 'MarkerEdgeColor', 'k', ...
     'MarkerSize', 4, 'LineWidth', 0.75);              % electrode 1 (visible on black)
% ventral up, patient right on the viewer's left
if p.cfgd.model.ventral_is_ymax, set(ax, 'YDir', 'normal'); else, set(ax, 'YDir', 'reverse'); end
if p.cfgd.model.right_is_xmin,   set(ax, 'XDir', 'normal'); else, set(ax, 'XDir', 'reverse'); end
end

function E = elec_xy(fmdl)
E = nan(numel(fmdl.electrode), 2);
for i = 1:numel(fmdl.electrode)
    E(i, :) = mean(fmdl.nodes(fmdl.electrode(i).nodes, 1:2), 1);
end
end

function m = draeger_cmap(type)
% Draeger colour map of EIDORS calc_colours ('draeger-tidal' /
% 'draeger-difference', including its window_range), as a MATLAB colormap
% for impedance-sign data on a symmetric clim. calc_colours scales
% conductivity-sign data to [-1 1] and shows a conductivity DECREASE
% (impedance increase, ventilation) as blue/white, so the map is flipped.
% Row 1 of the EIDORS map is the background colour and is dropped.
try
    old = calc_colours('cmap_type');
catch
    calc_colours('defaults'); old = calc_colours('cmap_type');
end
calc_colours('cmap_type', type);
c = calc_colours('colourmap');
calc_colours('cmap_type', old);                 % leave the EIDORS globals as found
m = flipud(c(2:end, :));
end
