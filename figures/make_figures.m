function make_figures(which)
%MAKE_FIGURES  Draw the manuscript figures from the saved run outputs.
%   make_figures()          all figures
%   make_figures([2 3])     selected figures (5 = image panels + checks)
%   No experiment is rerun except fig_real_images (Fig. 5 image panels),
%   which reconstructs the real recordings once (about a minute).
%   Output: figures/out/figN_*.{pdf,svg,png}; run folders: fig_runs.m.
%
%   Author: Hoang Nhut Huynh

if nargin < 1, which = 1:8; end
here = fileparts(mfilename('fullpath')); addpath(here, fileparts(here));
F = {@fig1_framework, @fig2_error_budget, @fig3_coverage, @fig4_costa_sim, ...
     {@fig_real_images, @fig5_real_checks}, @fig6_peep_absolute, @fig7_differential, ...
     @fig8_costa_real};
for k = which(:)'
    fs = F{k}; if ~iscell(fs), fs = {fs}; end
    for j = 1:numel(fs)
        try
            fs{j}();
        catch ME
            fprintf(2, 'Fig. %d (%s) FAILED: %s\n', k, func2str(fs{j}), ME.message);
            fprintf(2, '%s\n', getReport(ME, 'basic', 'hyperlinks', 'off'));
        end
    end
end
end
