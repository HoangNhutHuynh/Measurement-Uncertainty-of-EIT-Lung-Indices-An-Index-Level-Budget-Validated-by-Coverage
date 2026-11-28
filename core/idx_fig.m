function fh = idx_fig(cfg, varargin)
%IDX_FIG  New figure, invisible unless cfg.run.show_figs is true.
%   Author: Hoang Nhut Huynh
if cfg.run.show_figs, vis = 'on'; else, vis = 'off'; end
fh = figure('Visible', vis, 'Color', 'w', varargin{:});
end
