clear; clc; close all;
scriptDir = fileparts(mfilename('fullpath'));
addpath(scriptDir); % so cylinder_volume.m (same folder) is found from any current folder
dataFolder = fullfile(scriptDir, '..', 'data', 'OME25', 'IMEP3000');

%% Units and constants
mm = 1e-3;
dm = 0.1;
bara = 1e5;
kWhr = 1000*3600;
volperc = 0.01;
ppm = 1e-6;
g = 1e-3;

%molar masses with units [kg/mol]
M_NO2 = 46.0055e-3;
M_CO2 = 44.0095e-3;
M_CO  = 28.0100e-3;
M_HC  = 13.8500e-3;
M_exh = 28.8e-3; % mean molar mass of diesel exhaust, assuming the value to be close to air

% CO2 equivalency factors
GWP_CO2 = 1;
GWP_HC  = 3.4;
GWP_CO  = 0;

CaResolution = 0.2; % crank-angle resolution [deg] of the input data

% engine
Cyl.Bore = 104*mm;
Cyl.Stroke = 85*mm;
Cyl.ConRod = 136.5*mm;
Cyl.CompressionRatio = 21.5;
Cyl.TDCangle = 0;

N = 1500; % engine speed [rpm]
n_R = 2;  % revolutions per work cycle

% fuel properties
LHV = 44.0e6;

%% load manual emissions CSV
emissionsFile = fullfile(dataFolder, 'emission_sweep.csv');
emissionsTab = readtable(emissionsFile, 'VariableNamingRule', 'preserve');

%% testing data
runs = {
    14, fullfile(dataFolder, '20261202_0000001_OME25_1500RPM_IMEP3,0_18_fdaq.txt'), fullfile(dataFolder, '20261202_0000001_OME25_1500RPM_IMEP3,0_18_sdaq.txt');
    15, fullfile(dataFolder, '20261202_0000002_OME25_1500RPM_IMEP3,0_18_fdaq.txt'), fullfile(dataFolder, '20261202_0000002_OME25_1500RPM_IMEP3,0_18_sdaq.txt');
    16, fullfile(dataFolder, '20261202_0000003_OME25_1500RPM_IMEP3,0_18_fdaq.txt'), fullfile(dataFolder, '20261202_0000003_OME25_1500RPM_IMEP3,0_18_sdaq.txt');
    17, fullfile(dataFolder, '20261202_0000004_OME25_1500RPM_IMEP3,0_18_fdaq.txt'), fullfile(dataFolder, '20261202_0000004_OME25_1500RPM_IMEP3,0_18_sdaq.txt');
    18, fullfile(dataFolder, '20261202_0000005_OME25_1500RPM_IMEP3,0_18_fdaq.txt'), fullfile(dataFolder, '20261202_0000005_OME25_1500RPM_IMEP3,0_18_sdaq.txt');
    19, fullfile(dataFolder, '20261202_0000006_OME25_1500RPM_IMEP3,0_18_fdaq.txt'), fullfile(dataFolder, '20261202_0000006_OME25_1500RPM_IMEP3,0_18_sdaq.txt');
    20, fullfile(dataFolder, '20261202_0000007_OME25_1500RPM_IMEP3,0_18_fdaq.txt'), fullfile(dataFolder, '20261202_0000007_OME25_1500RPM_IMEP3,0_18_sdaq.txt');
    21, fullfile(dataFolder, '20261202_0000008_OME25_1500RPM_IMEP3,0_18_fdaq.txt'), fullfile(dataFolder, '20261202_0000008_OME25_1500RPM_IMEP3,0_18_sdaq.txt');
};

Nruns = size(runs, 1);

% create empty arrays
sweep.SOI    = zeros(1, Nruns);
sweep.IMEP   = zeros(1, Nruns);
sweep.P_i    = zeros(1, Nruns);
sweep.eta_i  = zeros(1, Nruns);
sweep.isfc   = zeros(1, Nruns);
sweep.isCO2  = zeros(1, Nruns);
sweep.isCO2e = zeros(1, Nruns);
sweep.isNOx  = zeros(1, Nruns);
sweep.isCO   = zeros(1, Nruns);
sweep.isHC   = zeros(1, Nruns);
sweep.FSN    = zeros(1, Nruns);
sweep.Lambda = zeros(1, Nruns);
sweep.O2     = zeros(1, Nruns);
sweep.CA50   = zeros(1, Nruns);
sweep.Pmax   = zeros(1, Nruns);

NptsPerCycle = round(720 / CaResolution);
pMeanAll = zeros(NptsPerCycle, Nruns);
aROHRAll = zeros(NptsPerCycle, Nruns);

%% sweep
for r = 1:Nruns
    soi = runs{r, 1};
    fdaqFile = runs{r, 2};
    sdaqFile = runs{r, 3};
    
    % load fast
    if ~exist(fdaqFile, 'file')
        error('Fast DAQ file not found: %s', fdaqFile);
    end
    dataIn = readmatrix(fdaqFile);
    dataIn = dataIn(all(isfinite(dataIn), 2), :); % filter invalid
    
    Ncycles = size(dataIn, 1) / NptsPerCycle;
    Ca = reshape(dataIn(:,1), NptsPerCycle, Ncycles);
    p = reshape(dataIn(:,2), NptsPerCycle, Ncycles) * bara;
    CaVec = Ca(:,1);
    
    % load slow
    slowIn = readmatrix(sdaqFile);
    slowIn = slowIn(all(isfinite(slowIn), 2), :);
    meas.mdot_f   = mean(slowIn(:,1), 'omitnan') * g;
    meas.mdot_air = mean(slowIn(:,2), 'omitnan') * g;
    
    rowIdx = (emissionsTab.SOI == soi);
    
    if any(rowIdx)
        meas.FSN    = emissionsTab.FSN(rowIdx);
        meas.X_CO   = emissionsTab.CO(rowIdx) * ppm;
        meas.X_CO2  = emissionsTab.CO2(rowIdx) * volperc;
        meas.X_HC   = emissionsTab.HC(rowIdx) * ppm;
        meas.X_O2   = emissionsTab.O2(rowIdx) * volperc;
        meas.X_NOx  = emissionsTab.NOx(rowIdx) * ppm;
        meas.Lambda = emissionsTab.Lambda(rowIdx);
    else
        warning('SOI %.1f not found in CSV', soi);
        meas.X_CO2  = mean(slowIn(:,3), 'omitnan') * volperc;
        meas.X_NOx  = mean(slowIn(:,4), 'omitnan') * ppm;
        meas.FSN    = NaN;
        meas.X_CO   = NaN;
        meas.X_HC   = NaN;
        meas.X_O2   = NaN;
        meas.Lambda = NaN;
    end
    
    %% pressure pre-processing
    %pegging
    p_intake = 1.0 * bara;
    
    %% taking average of pressures at CA -180
    [~, idx_BDC] = min(abs(CaVec - (-180))); % array of indexes for intake BDC
    p_mean_BDC = mean(p(idx_BDC, :));        % average raw pressure across all CA -180
    offset = p_intake - p_mean_BDC;          % calculate offset
    p_pegged = p + offset;                   % apply offset to pressure values
    
    %filtering
    polyOrder = 2;
    frameLen = 15;
    p_clean = sgolayfilt(p_pegged, polyOrder, frameLen, [], 1); % apply savitzky golay noise filter
    p = p_clean;
    
    %% Cylinder volume (slider-crank)
    % Uses cylinder_volume.m wrote by Rivan in the last SSA.
    V = cylinder_volume(CaVec, Cyl); % [m^3]
    Vd = pi/4 * Cyl.Bore^2 * Cyl.Stroke; % displacement volume [m^3]
    Vc = Vd / (Cyl.CompressionRatio - 1); % clearance volume [m^3]
    
    %% Actual work per cycle
    Vloop = [V; V(1)];
    W_i = zeros(1, Ncycles);
    for j = 1:Ncycles
        pLoop = [p(:,j); p(1,j)];
        W_i(j) = trapz(Vloop, pLoop); % [J]
    end
    
    %% IMEP
    IMEP = W_i / Vd; % [Pa]
    
    %% Indicated power and efficiency
    P_i     = W_i * N / (60*n_R);     % [W]
    m_f_cyc = meas.mdot_f * 60*n_R / N; % fuel mass per cycle [kg]
    eta_i   = W_i ./ (m_f_cyc * LHV); % [-]
    
    %% Indicated specific fuel consumption
    isfc = meas.mdot_f ./ P_i; % [kg/J]
    
    %% isNOx, isCO2
    mdot_exh = meas.mdot_air + meas.mdot_f;            % [kg/s]
    mdot_NOx = meas.X_NOx * (M_NO2/M_exh) * mdot_exh;  % [kg/s]
    mdot_CO2 = meas.X_CO2 * (M_CO2/M_exh) * mdot_exh;  % [kg/s]
    mdot_CO  = meas.X_CO  * (M_CO /M_exh) * mdot_exh;  % [kg/s]
    mdot_HC  = meas.X_HC  * (M_HC /M_exh) * mdot_exh;  % [kg/s]
    
    isNOx = mdot_NOx ./ P_i; % [kg/J]
    isCO2 = mdot_CO2 ./ P_i; % [kg/J]
    isCO  = mdot_CO  ./ P_i; % [kg/J]
    isHC  = mdot_HC  ./ P_i; % [kg/J]
    
    %% Heat Release Rate (aROHR) & CA50 Phasing
    pMean = mean(p, 2);
    gamma = 1.35; % specific heat ratio
    dpdCa = gradient(pMean, CaResolution);
    dVdCa = gradient(V, CaResolution);
    aROHR = (gamma/(gamma-1))*pMean.*dVdCa + (1/(gamma-1))*V.*dpdCa; % [J/deg]
    
    % Cumulative Heat Release & CA50 (integrated from -30 to +60 deg ATDC)
    idxComb = find(CaVec >= -30 & CaVec <= 60);
    Q_cum = cumtrapz(CaVec(idxComb), aROHR(idxComb));
    XB = Q_cum / Q_cum(end); % Mass Fraction Burned
    [~, idx50] = min(abs(XB - 0.50));
    CA50_val = CaVec(idxComb(idx50));
    
    %% Store Run Averages
    toGkWh = 1/g * kWhr;
    sweep.SOI(r)    = soi;
    sweep.IMEP(r)   = mean(IMEP) / bara;
    sweep.P_i(r)    = mean(P_i) / 1e3;
    sweep.eta_i(r)  = mean(eta_i) * 100;
    sweep.isfc(r)   = mean(isfc) * toGkWh;
    sweep.isCO2(r)  = mean(isCO2) * toGkWh;
    sweep.isNOx(r)  = mean(isNOx) * toGkWh;
    sweep.isCO(r)   = mean(isCO) * toGkWh;
    sweep.isHC(r)   = mean(isHC) * toGkWh;
    sweep.isCO2e(r) = (GWP_CO2 * sweep.isCO2(r)) + ...
                      (GWP_HC  * sweep.isHC(r))  + ...
                      (GWP_CO  * sweep.isCO(r));
    sweep.FSN(r)    = meas.FSN;
    sweep.Lambda(r) = meas.Lambda;
    sweep.O2(r)     = meas.X_O2 / volperc;
    sweep.CA50(r)   = CA50_val;
    sweep.Pmax(r)   = max(pMean) / bara;
    
    pMeanAll(:, r) = pMean / bara;
    aROHRAll(:, r) = aROHR;
end

%% Print Summary Results Table
fprintf('\n============================== INJECTION TIMING SWEEP SUMMARY (HVO @ IMEP = 2.0 bar) ==============================\n');
fprintf(' SOI [°BTDC] | IMEP [bar] | eta_i [%%] | isfc [g/kWh] | isNOx [g/kWh] | isCO2e [g/kWh] | FSN [-] | Lambda | CA50 [°ATDC]\n');
fprintf(' ------------------------------------------------------------------------------------------------------------------\n');
for r = 1:Nruns
    fprintf(' %5.1f | %5.2f | %5.2f | %7.1f | %6.2f | %7.1f | %5.2f | %5.2f | %5.1f\n', ...
        sweep.SOI(r), sweep.IMEP(r), sweep.eta_i(r), sweep.isfc(r), sweep.isNOx(r), sweep.isCO2e(r), sweep.FSN(r), sweep.Lambda(r), sweep.CA50(r));
end
fprintf('===================================================================================================================\n');

%% Visualizations (Dark Mode Tabbed Window)
cBlue  = [0.35 0.65 1.00]; % Bright blue for dark background
cBlue2 = [0.40 0.85 0.95]; % Cyan-blue
cRed   = [0.95 0.35 0.35]; % Coral red
cGreen = [0.30 0.85 0.50]; % Emerald green
cGray  = [0.85 0.85 0.85]; % Light gray for FSN
colors = turbo(Nruns);     % High-contrast colormap on dark background

bgDark = [0.12 0.12 0.14]; % Window/tab background
axDark = [0.16 0.16 0.19]; % Plot area background

mainFig = figure('Name', 'HVO Injection Sweep Analysis', 'Position', [100 100 1100 650], 'Color', bgDark);
if isprop(mainFig, 'Theme')
    mainFig.Theme = 'dark'; % Native dark theme for tabs/toolbars (R2025a+)
end
tabGroup = uitabgroup(mainFig);

% --- Tab 1: Pressure Traces Across Injection Timings ---
tab1 = uitab(tabGroup, 'Title', 'Pressure Traces', 'BackgroundColor', bgDark);
ax1 = axes(tab1);
hold(ax1, 'on');
for r = 1:Nruns
    plot(ax1, CaVec, pMeanAll(:,r), 'LineWidth', 1.8, 'Color', colors(r,:), ...
        'DisplayName', sprintf('SOI = %.1f° BTDC', sweep.SOI(r)));
end
xlabel(ax1, 'Crank angle \theta [deg]');
ylabel(ax1, 'p [bar]');
title(ax1, 'In-Cylinder Pressure Traces across Start of Injection (SOI) Sweep');
xlim(ax1, [-40 60]);
grid(ax1, 'on');
legend(ax1, 'Location', 'northeast');

% --- Tab 2: Heat Release & CA50 Phasing ---
tab2 = uitab(tabGroup, 'Title', 'Heat Release (aROHR)', 'BackgroundColor', bgDark);
ax2 = axes(tab2);
hold(ax2, 'on');
for r = 1:Nruns
    plot(ax2, CaVec, aROHRAll(:,r), 'LineWidth', 1.8, 'Color', colors(r,:), ...
        'DisplayName', sprintf('SOI = %.1f° (CA50 = %.1f°)', sweep.SOI(r), sweep.CA50(r)));
end
xlabel(ax2, 'Crank angle \theta [deg]');
ylabel(ax2, 'aROHR [J/deg]');
title(ax2, 'Apparent Rate of Heat Release (aROHR) & Combustion Phasing');
xlim(ax2, [-20 50]);
grid(ax2, 'on');
legend(ax2, 'Location', 'northeast');

% --- Tab 3: KPI Performance Trade-Off Curves vs SOI ---
tab3 = uitab(tabGroup, 'Title', 'KPI Trade-Offs', 'BackgroundColor', bgDark);
t3Grid = tiledlayout(tab3, 2, 2, 'Padding', 'compact', 'TileSpacing', 'compact');
title(t3Grid, 'HVO Performance & NO_x vs Start of Injection (IMEP = 2.0 bar)', 'FontWeight', 'bold', 'FontSize', 13, 'Color', 'w');

ax3_1 = nexttile(t3Grid);
plot(ax3_1, sweep.SOI, sweep.eta_i, 'o-', 'Color', cBlue, 'LineWidth', 2, 'MarkerFaceColor', cBlue);
xlabel(ax3_1, 'Start of Injection [° BTDC]');
ylabel(ax3_1, '\eta_i [%]');
title(ax3_1, 'Indicated Thermal Efficiency');
grid(ax3_1, 'on');

ax3_2 = nexttile(t3Grid);
plot(ax3_2, sweep.SOI, sweep.CA50, 's-', 'Color', cRed, 'LineWidth', 2, 'MarkerFaceColor', cRed);
xlabel(ax3_2, 'Start of Injection [° BTDC]');
ylabel(ax3_2, 'CA50 [° ATDC]');
title(ax3_2, 'Combustion Phasing (CA50)');
grid(ax3_2, 'on');

ax3_3 = nexttile(t3Grid);
plot(ax3_3, sweep.SOI, sweep.isfc, '^--', 'Color', cBlue2, 'LineWidth', 2, 'MarkerFaceColor', cBlue2);
xlabel(ax3_3, 'Start of Injection [° BTDC]');
ylabel(ax3_3, 'isfc [g/kWh]');
title(ax3_3, 'Specific Fuel Consumption');
grid(ax3_3, 'on');

ax3_4 = nexttile(t3Grid);
plot(ax3_4, sweep.SOI, sweep.isNOx, 'd--', 'Color', cRed, 'LineWidth', 2, 'MarkerFaceColor', cRed);
xlabel(ax3_4, 'Start of Injection [° BTDC]');
ylabel(ax3_4, 'isNO_x [g/kWh]');
title(ax3_4, 'Specific NO_x Emissions');
grid(ax3_4, 'on');

% --- Tab 4: Tailpipe Emissions & CO2e ---
tab4 = uitab(tabGroup, 'Title', 'Tailpipe Emissions & CO2e', 'BackgroundColor', bgDark);
t4Grid = tiledlayout(tab4, 2, 2, 'Padding', 'compact', 'TileSpacing', 'compact');
title(t4Grid, 'HVO Tailpipe Emissions & CO_2-Equivalent Analysis', 'FontWeight', 'bold', 'FontSize', 13, 'Color', 'w');

ax4_1 = nexttile(t4Grid);
plot(ax4_1, sweep.SOI, sweep.isCO2e, 'o-', 'Color', cGreen, 'LineWidth', 2, 'MarkerFaceColor', cGreen);
xlabel(ax4_1, 'Start of Injection [° BTDC]');
ylabel(ax4_1, 'isCO_{2}e [g/kWh]');
title(ax4_1, 'Specific CO_2-Equivalent Emissions');
grid(ax4_1, 'on');

ax4_2 = nexttile(t4Grid);
plot(ax4_2, sweep.SOI, sweep.FSN, 's-', 'Color', cGray, 'LineWidth', 2, 'MarkerFaceColor', cGray);
xlabel(ax4_2, 'Start of Injection [° BTDC]');
ylabel(ax4_2, 'FSN [-]');
title(ax4_2, 'Filter Smoke Number (Soot)');
grid(ax4_2, 'on');

ax4_3 = nexttile(t4Grid);
plot(ax4_3, sweep.SOI, sweep.isHC, '^-', 'Color', cRed, 'LineWidth', 2, 'MarkerFaceColor', cRed);
xlabel(ax4_3, 'Start of Injection [° BTDC]');
ylabel(ax4_3, 'isHC [g/kWh]');
title(ax4_3, 'Specific Unburned HC Emissions');
grid(ax4_3, 'on');

ax4_4 = nexttile(t4Grid);
plot(ax4_4, sweep.SOI, sweep.Lambda, 'd-', 'Color', cBlue2, 'LineWidth', 2, 'MarkerFaceColor', cBlue2);
xlabel(ax4_4, 'Start of Injection [° BTDC]');
ylabel(ax4_4, 'Lambda \lambda [-]');
title(ax4_4, 'Air-Fuel Equivalence Ratio');
grid(ax4_4, 'on');

%% Apply Dark Styling Across All Tabs
allAxes = findall(mainFig, 'Type', 'axes');
set(allAxes, ...
    'Color', axDark, ...
    'XColor', [0.9 0.9 0.9], ...
    'YColor', [0.9 0.9 0.9], ...
    'GridColor', [0.4 0.4 0.45], ...
    'GridAlpha', 0.5, ...
    'FontName', 'Arial', ...
    'FontSize', 11, ...
    'LineWidth', 1.2, ...
    'Box', 'off');

for ax = allAxes'
    ax.Title.Color = [1 1 1];
end

allLegends = findall(mainFig, 'Type', 'legend');
set(allLegends, 'Color', bgDark, 'TextColor', [0.95 0.95 0.95], 'EdgeColor', [0.5 0.5 0.5]);