clear; clc; close all;

scriptDir = fileparts(mfilename('fullpath'));
repoRoot  = fileparts(scriptDir);
addpath(scriptDir, fullfile(scriptDir, 'Helper Functions'));

%% ========================================================================
%% CASE SELECTION (Call get_case as many times as needed)
%% ========================================================================
caseNames = ["DIESEL_IMEP1500", "DIESEL_IMEP3000", "DIESEL_IMEP4500"];
% Add more case names to the array above as needed

nCases = numel(caseNames);
cases  = cell(1, nCases);
for c = 1:nCases
    cases{c} = get_case(caseNames(c), repoRoot);
end

%% ========================================================================
%% ENGINE CONSTANTS & EMISSIONS COMPUTATION
%% ========================================================================
eng    = engine_constants();
emStats = cell(1, nCases);

for c = 1:nCases
    cs    = cases{c};
    Nruns = size(cs.runs, 1);

    emissionsTab = table();
    if exist(cs.emissionsFile, 'file')
        emissionsTab = readtable(cs.emissionsFile);
    end

    s.SOI        = zeros(1, Nruns);
    s.isNOx      = zeros(1, Nruns); s.isNOx_err  = zeros(1, Nruns);
    s.isCO2      = zeros(1, Nruns); s.isCO2_err  = zeros(1, Nruns);
    s.isCO2e     = zeros(1, Nruns); s.isCO2e_err = zeros(1, Nruns);
    s.isCO       = zeros(1, Nruns); s.isCO_err   = zeros(1, Nruns);
    s.isHC       = zeros(1, Nruns); s.isHC_err   = zeros(1, Nruns);
    s.FSN        = zeros(1, Nruns); s.FSN_err    = zeros(1, Nruns);

    for r = 1:Nruns
        soi      = cs.runs{r, 1};
        fdaqFile = cs.runs{r, 2};
        sdaqFile = cs.runs{r, 3};

        dataIn = readmatrix(fdaqFile);
        dataIn = dataIn(all(isfinite(dataIn), 2), :);
        Ncycles = size(dataIn, 1) / eng.NptsPerCycle;

        Ca    = reshape(dataIn(:, 1), eng.NptsPerCycle, Ncycles);
        p_raw = reshape(dataIn(:, 2), eng.NptsPerCycle, Ncycles) * eng.bar;
        CaVec = Ca(:, 1);

        slowIn = readmatrix(sdaqFile);
        slowIn = slowIn(all(isfinite(slowIn), 2), :);
        mdot_f   = mean(slowIn(:, 1), 'omitnan') * eng.g;   % Col 1: fuel mass flow [g/s]
        p_int    = mean(slowIn(:, 4), 'omitnan') * eng.bar; % Col 4: intake pressure [bar]
        mdot_air = mean(slowIn(:, 5), 'omitnan') * eng.g;   % Col 5: air mass flow [g/s]
        if ~isfinite(p_int)
            p_int = cs.p_int;
        end

        [~, idx_BDC] = min(abs(CaVec - (-180)));
        p_pegged     = p_raw + (p_int - mean(p_raw(idx_BDC, :)));
        p_clean      = sgolayfilt(p_pegged, eng.polyOrder, eng.frameLen, [], 1);

        V     = cylinder_volume(CaVec, eng.Cyl);
        Vloop = [V; V(1)];
        W_i   = zeros(1, Ncycles);
        for j = 1:Ncycles
            W_i(j) = trapz(Vloop, [p_clean(:, j); p_clean(1, j)]);
        end
        P_i = W_i * eng.N / (60 * eng.n_R);

        if ~isempty(emissionsTab) && any(emissionsTab.SOI == soi)
            rowIdx  = (emissionsTab.SOI == soi);
            FSN_val = emissionsTab.FSN(rowIdx);
            X_CO    = emissionsTab.CO(rowIdx) * eng.ppm;
            X_CO2   = emissionsTab.CO2(rowIdx) * eng.volperc;
            X_HC    = emissionsTab.HC(rowIdx) * eng.ppm;
            X_NOx   = emissionsTab.NOx(rowIdx) * eng.ppm;
        else
            FSN_val = NaN;
            X_CO    = NaN;
            X_CO2   = NaN;
            X_HC    = NaN;
            X_NOx   = NaN;
        end

        mdot_exh  = mdot_air + mdot_f;
        isNOx_cyc = (X_NOx * (eng.M_NO2 / eng.M_exh) * mdot_exh) ./ P_i * eng.toGkWh;
        isCO2_cyc = (X_CO2 * (eng.M_CO2 / eng.M_exh) * mdot_exh) ./ P_i * eng.toGkWh;
        isCO_cyc  = (X_CO  * (eng.M_CO  / eng.M_exh) * mdot_exh) ./ P_i * eng.toGkWh;
        isHC_cyc  = (X_HC  * (eng.M_HC  / eng.M_exh) * mdot_exh) ./ P_i * eng.toGkWh;

        s.SOI(r)        = soi;
        s.isNOx(r)      = mean(isNOx_cyc, 'omitnan');
        s.isNOx_err(r)  = std(isNOx_cyc, 'omitnan');
        s.isCO2(r)      = mean(isCO2_cyc, 'omitnan');
        s.isCO2_err(r)  = std(isCO2_cyc, 'omitnan');
        s.isCO(r)       = mean(isCO_cyc, 'omitnan');
        s.isCO_err(r)   = std(isCO_cyc, 'omitnan');
        s.isHC(r)       = mean(isHC_cyc, 'omitnan');
        s.isHC_err(r)   = std(isHC_cyc, 'omitnan');
        s.isCO2e(r)     = eng.GWP_CO2 * s.isCO2(r) + eng.GWP_HC * s.isHC(r) + eng.GWP_CO * s.isCO(r);
        s.isCO2e_err(r) = sqrt((eng.GWP_CO2 * s.isCO2_err(r))^2 + (eng.GWP_HC * s.isHC_err(r))^2 + (eng.GWP_CO * s.isCO_err(r))^2);
        s.FSN(r)        = mean(FSN_val, 'omitnan');
        s.FSN_err(r)    = std(FSN_val, 'omitnan');
    end
    emStats{c} = s;
end

%% ========================================================================
%% PLOT EMISSIONS WITH ERROR BARS
%% ========================================================================
fields = {
    'isNOx',  'isNOx_err',  'isNO_x [g/kWhr]',  'Specific NO_x Emissions';
    'isCO2e', 'isCO2e_err', 'isCO_2e [g/kWhr]', 'Specific CO_2e Emissions';
    'isCO',   'isCO_err',   'isCO [g/kWhr]',    'Specific CO Emissions';
    'isHC',   'isHC_err',   'isHC [g/kWhr]',    'Specific HC Emissions';
    'FSN',    'FSN_err',    'FSN [-]',          'Filter Smoke Number'
};

fig = figure('Name', 'Emissions Sweep', 'Position', [100 100 1200 700]);
tl  = tiledlayout(fig, 2, 3, 'Padding', 'compact', 'TileSpacing', 'compact');
title(tl, 'Emissions vs. Start of Injection (Mean \pm Std Dev)', 'FontWeight', 'bold');

cols = lines(nCases);
for k = 1:size(fields, 1)
    ax = nexttile(tl);
    hold(ax, 'on');
    for c = 1:nCases
        st = emStats{c};
        errorbar(ax, st.SOI, st.(fields{k, 1}), st.(fields{k, 2}), '-o', ...
            'LineWidth', 1.6, 'Color', cols(c, :), 'MarkerFaceColor', cols(c, :), ...
            'DisplayName', caseNames(c));
    end
    xlabel(ax, 'SOI [deg BTDC]');
    ylabel(ax, fields{k, 3});
    title(ax, fields{k, 4});
    grid(ax, 'on');
    legend(ax, 'Location', 'best', 'Interpreter', 'none');
end