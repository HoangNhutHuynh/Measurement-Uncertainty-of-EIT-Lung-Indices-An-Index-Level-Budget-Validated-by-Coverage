function setup_idxuq(eidors_startup)
%SETUP_IDXUQ  Add EIT_IdxUQ to the path and start EIDORS if needed.
%   setup_idxuq()                      uses <this folder>\eidors-v3.12-ng\eidors\startup.m
%   setup_idxuq('X:\...\eidors\startup.m')   any other EIDORS copy
%   Every path in the package is relative to this folder, so the whole
%   folder can be moved (e.g. to D:\Nhut\EIT_IdxUQ) without editing code.
%   Requirements: MATLAB R2019b+ (core only, no toolboxes, no parfor),
%   EIDORS v3.12-ng (Netgen for mk_library_model the first time).
%
%   Author: Hoang Nhut Huynh

root = fileparts(mfilename('fullpath'));
addpath(root, fullfile(root, 'config'), fullfile(root, 'core'), fullfile(root, 'sim'), ...
        fullfile(root, 'logging'), fullfile(root, 'experiments'), fullfile(root, 'data'));
if exist('eidors_obj', 'file') ~= 2
    if nargin < 1 || isempty(eidors_startup)
        eidors_startup = fullfile(root, 'eidors-v3.12-ng', 'eidors', 'startup.m');
    end
    if exist(eidors_startup, 'file') ~= 2
        error('IdxUQ:eidors', 'EIDORS startup not found: %s\nCall setup_idxuq(''<eidors>\\startup.m'').', ...
            eidors_startup);
    end
    run(eidors_startup);
end
fprintf('EIT_IdxUQ ready (%s)\n', root);
end
