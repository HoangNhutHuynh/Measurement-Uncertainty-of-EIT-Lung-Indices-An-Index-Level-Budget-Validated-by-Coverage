function S = figstyle()
%FIGSTYLE  House style of the manuscript figures (IEEE column sizes).
%   Sizes in cm; fonts in pt at final print size (no scaling in LaTeX:
%   include with width = \columnwidth or \textwidth).
%   Colours: Okabe-Ito (colour-blind safe); every series also differs in
%   marker shape so that the figures survive grey-scale printing.
%
%   Author: Hoang Nhut Huynh

% Revision 2026-11-23 (review M10): Elsevier artwork widths and larger text.
% With 7 pt the exported PDFs measured 6.8 pt and shrank to about 6.2 pt
% when scaled into the manuscript; 7.5 / 8.5 pt keeps every label >= 7 pt
% at final size. Previous IEEE values: w1 8.89, w2 18.19, fs 7, fsl 8.
% Revision 2026-11-25 (IEEE Sensors Journal): back to IEEE widths so that the
% figures are included without scaling and every label stays at 7.5 pt.
S.w1  = 8.89;                 % IEEE single column (3.5 in)
S.w2  = 18.1;                 % IEEE full width (7.16 in, small margin)
S.font = 'Arial';
S.fs  = 7.5;                  % tick labels, legends
S.fsl = 8.5;                  % axis labels, panel titles
S.lw  = 0.75;
S.ms  = 3.5;

S.c.noise = [0.50 0.50 0.50];  S.mk.noise = 'o';
S.c.mod   = [0.90 0.60 0.00];  S.mk.mod   = 's';
S.c.shift = [0.00 0.45 0.70];  S.mk.shift = '^';
S.c.hyb   = [0 0 0];
S.c.naive = [0.80 0.80 0.80];
S.c.res   = [0.84 0.37 0.00];  % resolution bias (vermillion)
S.c.cl    = [0.84 0.37 0.00];  % collapse
S.c.od    = [0.00 0.45 0.70];  % overdistension
S.c.band  = [0.90 0.90 0.90];

S.methods = {'GN_laplace@0.3', 'GN_laplace@1', 'GN_noser@0.3', 'GN_noser@1', ...
             'GN_tikhonov@1', 'GREIT2D@0.01', 'GREIT2D@0.1', 'GREIT2D@1'};
S.mlab    = {'Lap 0.3', 'Lap 1', 'NOSER 0.3', 'NOSER 1', 'Tikh 1', ...
             'GREIT 0.01', 'GREIT 0.1', 'GREIT 1'};
S.mcode   = {'L.3', 'L1', 'N.3', 'N1', 'T1', 'G.01', 'G.1', 'G1'};   % short tick labels
S.idx  = {'GI', 'CoV', 'RL', 'dEELI_rel'};
S.ilab = {'GI', 'CoV', 'RL', '\DeltaEELI_{rel}'};
S.z    = 1.959964;
end
