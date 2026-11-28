function runlog_savefig(R, fh, name)
%RUNLOG_SAVEFIG  Save a figure as PNG (120 dpi) in the run folder and close it.
%   Nothing is written when cfg.run.save_figs is false (R.save_figs).
%   No .fig files are written (they are large).
%
%   Author: Hoang Nhut Huynh

if R.save_figs
    print(fh, fullfile(R.dir, [name '.png']), '-dpng', '-r120');
end
close(fh);
end
