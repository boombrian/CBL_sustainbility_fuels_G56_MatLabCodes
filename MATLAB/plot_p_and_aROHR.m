clear; clc; close all;

scriptDir = fileparts(mfilename('fullpath'));
repoRoot  = fileparts(scriptDir);
addpath(genpath(scriptDir));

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
targetSOI = 18; % [deg BTDC] SOI compared across IMEP cases

%% ========================================================================
%% ENGINE CONSTANTS & PROCESSING
%% ========================================================================
eng    = engine_constants();

results = repmat(struct('name', "", 'label', "", 'SOI', [], 'CaVec', [], ...
    'pMeanBar', [], 'aROHR', [], 'CA50', []), 1, nCases);

for c = 1:nCases
    cs    = cases{c};
    Nruns = size(cs.runs, 1);

    SOI_vec   = zeros(1, Nruns);
    pMeanBar  = zeros(eng.NptsPerCycle, Nruns);
    aROHR_all = zeros(eng.NptsPerCycle, Nruns);
    CA50_vec  = zeros(1, Nruns);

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

        p_int_run = cs.p_int;
        if exist(sdaqFile, 'file')
            slowIn = readmatrix(sdaqFile);
            slowIn = slowIn(all(isfinite(slowIn), 2), :);
            p_col4 = mean(slowIn(:, 4), 'omitnan') * eng.bar; % Col 4: p_int [bar -> Pa]
            if isfinite(p_col4)
                p_int_run = p_col4;
            end
        end

        % Peg at BDC (-180 deg CA) and apply Savitzky-Golay filter
        [~, idx_BDC] = min(abs(CaVec - (-180)));
        p_pegged     = p_raw + (p_int_run - mean(p_raw(idx_BDC, :)));
        p_clean      = sgolayfilt(p_pegged, eng.polyOrder, eng.frameLen, [], 1);

        V     = cylinder_volume(CaVec, eng.Cyl);
        pMean = mean(p_clean, 2);
        dpdCa = gradient(pMean, eng.CaResolution);
        dVdCa = gradient(V, eng.CaResolution);
        gamma_CA = gamma_profile(CaVec, pMean, V, slowIn, cs.fuelName, eng);
        aROHR    = (gamma_CA ./ (gamma_CA - 1)) .* pMean .* dVdCa + (1 ./ (gamma_CA - 1)) .* V .* dpdCa;

        idxComb = find(CaVec >= -30 & CaVec <= 60);
        Q_cum   = cumtrapz(CaVec(idxComb), aROHR(idxComb));
        XB      = Q_cum / Q_cum(end);
        [~, idx50] = min(abs(XB - 0.50));

        SOI_vec(r)    = soi;
        pMeanBar(:, r) = pMean / eng.bar;
        aROHR_all(:, r) = aROHR;
        CA50_vec(r)   = CaVec(idxComb(idx50));
    end

    results(c).name     = char(caseNames(c));
    results(c).label    = cs.label;
    results(c).SOI      = SOI_vec;
    results(c).CaVec    = CaVec;
    results(c).pMeanBar = pMeanBar;
    results(c).aROHR    = aROHR_all;
    results(c).CA50     = CA50_vec;
end

%% ========================================================================
%% PLOTTING: ONE TAB PER CASE (ALL SOIs) + ONE CROSS-CASE TAB (TARGET SOI)
%% ========================================================================
fig = figure('Name', 'Pressure and aROHR', 'Position', [100 100 1200 680]);
tg  = uitabgroup(fig);

for c = 1:nCases
    res = results(c);
    tab = uitab(tg, 'Title', res.name);
    tl  = tiledlayout(tab, 1, 2, 'Padding', 'compact', 'TileSpacing', 'compact');
    title(tl, {char(res.name), 'Pressure & aROHR Across SOI (\gamma(CA) via NASA)'}, 'FontWeight', 'bold');

    cols = lines(numel(res.SOI));

    axP = nexttile(tl);
    hold(axP, 'on');
    for r = 1:numel(res.SOI)
        plot(axP, res.CaVec, res.pMeanBar(:, r), 'LineWidth', 1.6, 'Color', cols(r, :), ...
            'DisplayName', sprintf('SOI = %.1f° BTDC', res.SOI(r)));
    end
    xlim(axP, [-40 60]);
    xlabel(axP, 'Crank angle CA [deg]');
    ylabel(axP, 'p [bar]');
    title(axP, 'In-Cylinder Pressure');
    grid(axP, 'on');
    legend(axP, 'Location', 'northeast');

    axR = nexttile(tl);
    hold(axR, 'on');
    for r = 1:numel(res.SOI)
        plot(axR, res.CaVec, res.aROHR(:, r), 'LineWidth', 1.6, 'Color', cols(r, :), ...
            'DisplayName', sprintf('SOI = %.1f° BTDC (CA50 = %.1f°)', res.SOI(r), res.CA50(r)));
    end
    xlim(axR, [-20 50]);
    xlabel(axR, 'Crank angle CA [deg]');
    ylabel(axR, 'aROHR [J/CA]');
    title(axR, 'Apparent Rate of Heat Release');
    grid(axR, 'on');
    legend(axR, 'Location', 'northeast');
end

tabCmp = uitab(tg, 'Title', sprintf('SOI %.0f° Comparison', targetSOI));
tlCmp  = tiledlayout(tabCmp, 1, 2, 'Padding', 'compact', 'TileSpacing', 'compact');
title(tlCmp, sprintf('Comparison at SOI = %.1f° BTDC (\\gamma(CA) via NASA)', targetSOI), 'FontWeight', 'bold');

axCmpP = nexttile(tlCmp);
axCmpR = nexttile(tlCmp);
hold(axCmpP, 'on');
hold(axCmpR, 'on');
cmpCols = lines(nCases);

for c = 1:nCases
    res = results(c);
    idx = find(abs(res.SOI - targetSOI) < 1e-6, 1);
    if isempty(idx)
        warning('SOI %.1f not found in %s.', targetSOI, caseNames(c));
        continue;
    end
    
    dispLabel = char(caseNames(c)); % Uses exact string from caseNames ("HVO_IMEP2000", etc.)
    
    plot(axCmpP, res.CaVec, res.pMeanBar(:, idx), 'LineWidth', 2.0, 'Color', cmpCols(c, :), ...
        'DisplayName', dispLabel);
    plot(axCmpR, res.CaVec, res.aROHR(:, idx), 'LineWidth', 2.0, 'Color', cmpCols(c, :), ...
        'DisplayName', dispLabel);
end

xlim(axCmpP, [-40 60]);
xlabel(axCmpP, 'Crank angle CA [deg]');
ylabel(axCmpP, 'p [bar]');
title(axCmpP, sprintf('Pressure at SOI %.1f° BTDC', targetSOI));
grid(axCmpP, 'on');
lgdP = legend(axCmpP, 'Location', 'northeast', 'Interpreter', 'none');
lgdP.ItemTokenSize = [15, 18];

xlim(axCmpR, [-20 50]);
xlabel(axCmpR, 'Crank angle CA [deg]');
ylabel(axCmpR, 'aROHR [J/CA]');
title(axCmpR, sprintf('aROHR at SOI %.1f° BTDC', targetSOI));
grid(axCmpR, 'on');
lgdR = legend(axCmpR, 'Location', 'northeast', 'Interpreter', 'none');
lgdR.ItemTokenSize = [15, 18];