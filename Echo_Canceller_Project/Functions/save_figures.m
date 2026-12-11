function save_figures(prefix, varargin)
% SAVE_FIGURES  Save all open figures to Figures/<prefix>/ as PNG images (once only)
%   save_figures('phase0')                      saves new figures only
%   save_figures('phase0','overwrite',true)     re-saves everything
    p = inputParser;                                            % parse optional arguments
    addRequired(p, 'prefix');                                   % phase name, also the subfolder name
    addParameter(p, 'overwrite', false, @islogical);            % default: do not overwrite
    parse(p, prefix, varargin{:});
    overwrite = p.Results.overwrite;

    paths = setup_paths();                                      % get the project folders
    outDir = fullfile(paths.figures, prefix);                   % one subfolder per phase
    if ~isfolder(outDir), mkdir(outDir); end                    % create it if missing

    figs = findall(groot, 'Type', 'figure');                    % find all open figures
    figs = sort(figs);                                          % keep a stable order
    nSaved = 0; nSkipped = 0;
    for k = 1:numel(figs)
        f = figs(k);
        tag = get_figure_tag(f);                                % name from Name or title
        outFile = fullfile(outDir, sprintf('%s.png', tag));     % the folder already says the phase
        if ~overwrite && isfile(outFile)                        % already saved before -> skip
            nSkipped = nSkipped + 1;
            continue;
        end
        oldTheme = f.Theme;                                     % remember current theme
        f.Theme = 'light';                                      % force light theme for the saved image
        exportgraphics(f, outFile, 'Resolution', 300);          % save the figure as a PNG image
        f.Theme = oldTheme;                                     % restore the original theme
        nSaved = nSaved + 1;
    end
    fprintf('Saved %d new images, skipped %d existing, in %s\n', nSaved, nSkipped, outDir);
end

function tag = get_figure_tag(f)
% GET_FIGURE_TAG  Build a safe file tag from the figure Name or its title
    t = f.Name;                                                 % 1) figure Name property
    if isempty(t)
        ax = flipud(findall(f, 'Type', 'axes'));                % 2) axes in creation order
        for k = 1:numel(ax)
            s = ax(k).Title.String;                             % title text of this axes
            if iscell(s), s = strjoin(s, ' '); end              % multi-line title -> one string
            if ~isempty(s)
                t = char(s);                                    % use the first non-empty title
                break;
            end
        end
    end
    if isempty(t)
        t = sprintf('fig%d', f.Number);                         % 3) fall back to figure number
    end
    tag = matlab.lang.makeValidName(t);                         % make it safe for a file name
end