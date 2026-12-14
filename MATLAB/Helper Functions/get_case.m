function caseData = get_case(caseKey, repoRoot)
%GET_CASE Dynamically loads any <FUEL>_IMEP<mBAR> dataset from data/<FUEL>/IMEP<mBAR>/
%   Examples:
%     get_case("HVO_IMEP2000", repoRoot)
%     get_case("OME125_IMEP1350", repoRoot)
%     get_case("OME25_IMEP3000", repoRoot)

    arguments (Input)
        caseKey  (1,1) string
        repoRoot (1,1) string = string(fileparts(fileparts(mfilename('fullpath'))))
    end

    arguments (Output)
        caseData (1,1) struct
    end

    dataRoot = fullfile(repoRoot, 'data');

    % Parse caseKey: "<FUEL>_IMEP<mBAR>" (also still accepts optional "_1500" if used)
    tok = regexp(upper(strtrim(caseKey)), '^([A-Z0-9]+)(?:_\d+)?_IMEP(\d+)$', 'tokens', 'once');
    if isempty(tok)
        error('get_case:InvalidKey', 'Expected format "<FUEL>_IMEP<mBAR>" (e.g. "OME125_IMEP1350"), got "%s".', caseKey);
    end

    fuelName   = tok{1};
    imepMbar   = str2double(tok{2});
    imepBar    = imepMbar / 1000;
    imepFolder = sprintf('IMEP%d', imepMbar); % Direct 1:1 match: 1350 -> IMEP1350

    folderPath = fullfile(dataRoot, fuelName, imepFolder);
    if ~isfolder(folderPath)
        error('get_case:FolderNotFound', 'Folder not found: %s', folderPath);
    end

    fdaqFiles = dir(fullfile(folderPath, '*_fdaq.txt'));
    if isempty(fdaqFiles)
        error('get_case:NoFiles', 'No *_fdaq.txt files found in %s', folderPath);
    end

    runs = cell(numel(fdaqFiles), 3);
    for i = 1:numel(fdaqFiles)
        fName = fdaqFiles(i).name;

        % Match 2-digit SOI (with optional .5 or _5) right before _fdaq.txt
        soiTok = regexp(fName, '(?:CA|SOI?|_| )(\d{2}(?:[._]\d+)?)(?:SOI)?_fdaq\.txt$', ...
    'tokens', 'once', 'ignorecase');
        if isempty(soiTok)
            error('get_case:BadFilename', 'Could not extract SOI from "%s".', fName);
        end

        soi   = str2double(strrep(soiTok{1}, '_', '.'));
        sName = regexprep(fName, '_fdaq\.txt$', '_sdaq.txt', 'ignorecase');

        runs{i, 1} = soi;
        runs{i, 2} = fullfile(folderPath, fName);
        runs{i, 3} = fullfile(folderPath, sName);
    end

    % Sort runs by SOI ascending
    [~, order] = sort([runs{:, 1}]);
    runs = runs(order, :);

    caseData.key           = upper(strtrim(caseKey));
    caseData.name          = sprintf('IMEP ~%g bar', imepBar);
    caseData.label         = sprintf('%s @ 1500 RPM, IMEP ~%g bar', fuelName, imepBar);
    caseData.fuelName      = fuelName;
    caseData.folder        = folderPath;
    caseData.emissionsFile = fullfile(folderPath, 'emission_sweep.csv');
    caseData.p_int         = 1.0e5;
    caseData.runs          = runs;
end