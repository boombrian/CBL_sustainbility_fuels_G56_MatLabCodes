function caseData = get_case(caseKey, repoRoot)
%GET_CASE Returns a single IMEP case struct with file paths and DAQ runs.
%   caseData = get_case(caseKey) or get_case(caseKey, repoRoot)

    arguments (Input)
        caseKey  (1,1) string
        repoRoot (1,1) string = string(fileparts(fileparts(mfilename('fullpath'))))
    end

    arguments (Output)
        caseData (1,1) struct
    end

    dataRoot = fullfile(repoRoot, 'data');
    p_int_default = 1.0e5; % [Pa] (1.0 bara) fallback intake pressure

    switch upper(strtrim(caseKey))
        case "OME25_1500_IMEP3"
            caseData.key           = "OME25_1500_IMEP3";
            caseData.name          = "IMEP ~3 bar";
            caseData.label         = "OME25 @ 1500 RPM, IMEP ~3 bar";
            caseData.fuelName      = "OME25";
            caseData.folder        = fullfile(dataRoot, 'OME25', 'IMEP3000');
            caseData.emissionsFile = fullfile(caseData.folder, 'emission_sweep.csv');
            caseData.p_int         = p_int_default;
            caseData.runs = {
                14, fullfile(caseData.folder, '20261202_0000001_OME25_1500RPM_IMEP3,0_18_fdaq.txt'), fullfile(caseData.folder, '20261202_0000001_OME25_1500RPM_IMEP3,0_18_sdaq.txt');
                15, fullfile(caseData.folder, '20261202_0000002_OME25_1500RPM_IMEP3,0_18_fdaq.txt'), fullfile(caseData.folder, '20261202_0000002_OME25_1500RPM_IMEP3,0_18_sdaq.txt');
                16, fullfile(caseData.folder, '20261202_0000003_OME25_1500RPM_IMEP3,0_18_fdaq.txt'), fullfile(caseData.folder, '20261202_0000003_OME25_1500RPM_IMEP3,0_18_sdaq.txt');
                17, fullfile(caseData.folder, '20261202_0000004_OME25_1500RPM_IMEP3,0_18_fdaq.txt'), fullfile(caseData.folder, '20261202_0000004_OME25_1500RPM_IMEP3,0_18_sdaq.txt');
                18, fullfile(caseData.folder, '20261202_0000005_OME25_1500RPM_IMEP3,0_18_fdaq.txt'), fullfile(caseData.folder, '20261202_0000005_OME25_1500RPM_IMEP3,0_18_sdaq.txt');
                19, fullfile(caseData.folder, '20261202_0000006_OME25_1500RPM_IMEP3,0_18_fdaq.txt'), fullfile(caseData.folder, '20261202_0000006_OME25_1500RPM_IMEP3,0_18_sdaq.txt');
                20, fullfile(caseData.folder, '20261202_0000007_OME25_1500RPM_IMEP3,0_18_fdaq.txt'), fullfile(caseData.folder, '20261202_0000007_OME25_1500RPM_IMEP3,0_18_sdaq.txt');
                21, fullfile(caseData.folder, '20261202_0000008_OME25_1500RPM_IMEP3,0_18_fdaq.txt'), fullfile(caseData.folder, '20261202_0000008_OME25_1500RPM_IMEP3,0_18_sdaq.txt');
            };

        case "OME25_1500_IMEP2"
            caseData.key           = "OME25_1500_IMEP2";
            caseData.name          = "IMEP ~2 bar";
            caseData.label         = "OME25 @ 1500 RPM, IMEP ~2 bar";
            caseData.fuelName      = "OME25";
            caseData.folder        = fullfile(dataRoot, 'OME25', 'IMEP2000');
            caseData.emissionsFile = fullfile(caseData.folder, 'emission_sweep.csv');
            caseData.p_int         = p_int_default;
            caseData.runs = {
                14, fullfile(caseData.folder, '20261202_0000001_OME25_1500RPM_IMEP1,5_18_fdaq.txt'), fullfile(caseData.folder, '20261202_0000001_OME25_1500RPM_IMEP1,5_18_sdaq.txt');
                15, fullfile(caseData.folder, '20261202_0000002_OME25_1500RPM_IMEP1,5_18_fdaq.txt'), fullfile(caseData.folder, '20261202_0000002_OME25_1500RPM_IMEP1,5_18_sdaq.txt');
                16, fullfile(caseData.folder, '20261202_0000003_OME25_1500RPM_IMEP1,5_18_fdaq.txt'), fullfile(caseData.folder, '20261202_0000003_OME25_1500RPM_IMEP1,5_18_sdaq.txt');
                17, fullfile(caseData.folder, '20261202_0000004_OME25_1500RPM_IMEP1,5_18_fdaq.txt'), fullfile(caseData.folder, '20261202_0000004_OME25_1500RPM_IMEP1,5_18_sdaq.txt');
                18, fullfile(caseData.folder, '20261202_0000005_OME25_1500RPM_IMEP1,5_18_fdaq.txt'), fullfile(caseData.folder, '20261202_0000005_OME25_1500RPM_IMEP1,5_18_sdaq.txt');
                19, fullfile(caseData.folder, '20261202_0000006_OME25_1500RPM_IMEP1,5_18_fdaq.txt'), fullfile(caseData.folder, '20261202_0000006_OME25_1500RPM_IMEP1,5_18_sdaq.txt');
                20, fullfile(caseData.folder, '20261202_0000007_OME25_1500RPM_IMEP1,5_18_fdaq.txt'), fullfile(caseData.folder, '20261202_0000007_OME25_1500RPM_IMEP1,5_18_sdaq.txt');
                21, fullfile(caseData.folder, '20261202_0000008_OME25_1500RPM_IMEP1,5_18_fdaq.txt'), fullfile(caseData.folder, '20261202_0000008_OME25_1500RPM_IMEP1,5_18_sdaq.txt');
            };

        otherwise
            error('get_case:UnknownCase', 'Unknown case key "%s".', caseKey);
    end
end