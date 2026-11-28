function fh = fig_new(w_cm, h_cm)
%FIG_NEW  Invisible figure of the final print size (cm).
%   Author: Hoang Nhut Huynh
fh = figure('Units', 'centimeters', 'Position', [2 2 w_cm h_cm], 'Color', 'w', ...
            'Visible', 'off', 'PaperPositionMode', 'auto');
end
