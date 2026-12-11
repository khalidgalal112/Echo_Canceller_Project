function save_phase(phaseName, varargin)
% SAVE_PHASE  Save the given variables of the calling workspace to Data/<phaseName>_results.mat
%   save_phase('phase0', 'A', 'B', 'fr') saves only those variables.
%   save_phase('phase0') saves every variable in the calling workspace.

    paths = setup_paths();                                      % get the project folders
    if ~isfolder(paths.data), mkdir(paths.data); end            % create Data if missing
    outFile = fullfile(paths.data, [phaseName '_results.mat']); % build the file path from the phase name

    if isempty(varargin)                                        % no names given -> save everything
        vars = evalin('caller', 'who');                         % list variable names in the caller workspace
    else
        vars = varargin;                                        % save only the requested names
    end

    S = struct();                                               % container for the variables
    for k = 1:numel(vars)
        S.(vars{k}) = evalin('caller', vars{k});                % copy each variable from the caller
    end
    save(outFile, '-struct', 'S', '-v7.3');                     % save struct fields as separate variables
    fprintf('Saved %d variables to %s\n', numel(vars), outFile);
end