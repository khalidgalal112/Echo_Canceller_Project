function out = load_result(phaseName, varName)
% LOAD_RESULT  Load one variable (or all) from Data/<phaseName>_results.mat
%   x = load_result('phase0', 'ac') loads only the variable ac.
%   S = load_result('phase0') loads everything into a struct.

    paths  = setup_paths();                                     % get the project folders
    inFile = fullfile(paths.data, [phaseName '_results.mat']);  % build the file path
    if ~isfile(inFile)                                          % clear message if the phase was never run
        error('%s not found. Run %s first.', inFile, phaseName);
    end

    if nargin < 2
        out = load(inFile);                                     % no name -> load everything into a struct
    else
        S = load(inFile, varName);                              % load only this variable from disk
        out = S.(varName);                                      % return the variable itself
    end
end