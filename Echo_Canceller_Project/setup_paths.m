function paths = setup_paths()
    root = fileparts(mfilename('fullpath'));          % project root = folder that contains this file
    addpath(genpath(fullfile(root, 'Functions')));    % add Functions and all its subfolders (common, phase_0, phase_1, ...)
    paths.root    = root;                             % project root
    paths.audio   = fullfile(root, 'Audio');          % original audio files (read only)
    paths.data    = fullfile(root, 'Data');           % .mat files shared between phases
    paths.figures = fullfile(root, 'Figures');        % saved figures
end