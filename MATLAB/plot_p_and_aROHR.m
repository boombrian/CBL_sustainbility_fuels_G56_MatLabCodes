clear; clc; close all;

scriptDir = fileparts(mfilename('fullpath'));
repoRoot  = fileparts(scriptDir);
addpath(genpath(scriptDir));

%% ========================================================================
%% CASE SELECTION & SPECS
%% ========================================================================
caseNames = ["DIESEL_IMEP1500", "DIESEL_IMEP3000", "DIESEL_IMEP4500"];
targetSOI = 18; % [deg BTDC] SOI compared across IMEP cases

eng   = engine_constants();
uSpec = uncertainty_specs();

nCases = numel(caseNames);
cases  = cell(1, nCases);
for c = 1:nCases
    cases{c} = get_case(caseNames(c), repoRoot);
end

u_pint_Pa = uSpec.u_pint_bar * eng.bar;

%% ========================================================================
%% COMPUTE PRESSURE & aROHR (~95% CI OF MEAN + SEPARATE 1-SIGMA PARTS)
%% ========================================================================
errPartTemplate = struct( ...
    'p_cyc_bar', [], 'p_sens_bar', [], 'p_peg_bar', [], ...
    'arohr_pLoc', [], 'arohr_peg', [], 'arohr_theta', []);

results = repmat(struct('name', "", 'label', "", 'SOI', [], 'CaVec', [], ...
    'pMeanBar', [], 'pBand95Bar', [], 'aROHR', [], 'arohrBand95', [], ...
    'CA50', [], 'errParts', errPartTemplate), 1, nCases);

for c = 1:nCases
    cs    = cases{c};
    Nruns = size(cs.runs, 1);

    SOI_vec     = zeros(1, Nruns);
    pMeanBar    = zeros(eng.NptsPerCycle, Nruns);
    pBand95Bar  = zeros(eng.NptsPerCycle, Nruns);
    aROHR_all   = zeros(eng.NptsPerCycle, Nruns);
    arohrBand95 = zeros(eng.NptsPerCycle, Nruns);
    CA50_vec    = zeros(1, Nruns);
    errPartsRun = repmat(errPartTemplate, 1, Nruns);

    for r = 1:Nruns
        soi      = cs.runs{r, 1};
        fdaqFile = cs.runs{r, 2};
        sdaqFile = cs.runs{r, 3};

        dataIn  = readmatrix(fdaqFile);
        dataIn  = dataIn(all(isfinite(dataIn), 2), :);
        Ncycles = size(dataIn, 1) / eng.NptsPerCycle;
        tCrit   = uncertainty_tcrit(Ncycles);

        Ca    = reshape(dataIn(:, 1), eng.NptsPerCycle, Ncycles);
        p_raw = reshape(dataIn(:, 2), eng.NptsPerCycle, Ncycles) * eng.bar;
        CaVec = Ca(:, 1);

        p_int_run = cs.p_int;
        slowIn    = [];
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

        % 1-sigma pressure error components (no display resolution term)
        pMean_Pa   = mean(p_clean, 2);
        pSD_Pa     = std(p_clean, 0, 2);
        u_cyc_Pa   = pSD_Pa ./ sqrt(Ncycles);
        u_sens_Pa  = pressure_error(pMean_Pa ./ eng.bar, uSpec) .* eng.bar;
        u_peg_Pa   = sqrt(u_pint_Pa^2 + u_cyc_Pa(idx_BDC)^2);
        u_p_loc_Pa = sqrt(u_cyc_Pa.^2 + u_sens_Pa.^2);

        pBand95Bar(:, r) = (tCrit .* sqrt(u_p_loc_Pa.^2 + u_peg_Pa^2)) ./ eng.bar;
        pMeanBar(:, r)   = pMean_Pa ./ eng.bar;

        % Baseline aROHR & CA50
        V        = cylinder_volume(CaVec, eng.Cyl);
        dpdCa    = gradient(pMean_Pa, eng.CaResolution);
        dVdCa    = gradient(V, eng.CaResolution);
        gamma_CA = gamma_profile(CaVec, pMean_Pa, V, slowIn, cs.fuelName, eng);
        aROHR    = (gamma_CA ./ (gamma_CA - 1)) .* pMean_Pa .* dVdCa + ...
                   (1 ./ (gamma_CA - 1)) .* V .* dpdCa;

        [u_arohr_1sig, arohrContrib] = arohr_error_breakdown(CaVec, pMean_Pa, ...
            u_p_loc_Pa, u_peg_Pa, uSpec.u_theta_1sig, slowIn, cs.fuelName, eng);
        arohrBand95(:, r) = tCrit .* u_arohr_1sig;
        aROHR_all(:, r)   = aROHR;

        idxComb    = find(CaVec >= -30 & CaVec <= 60);
        Q_cum      = cumtrapz(CaVec(idxComb), aROHR(idxComb));
        XB         = Q_cum / Q_cum(end);
        [~, idx50] = min(abs(XB - 0.50));

        SOI_vec(r)  = soi;
        CA50_vec(r) = CaVec(idxComb(idx50));

        errPartsRun(r).p_cyc_bar   = u_cyc_Pa ./ eng.bar;
        errPartsRun(r).p_sens_bar  = u_sens_Pa ./ eng.bar;
        errPartsRun(r).p_peg_bar   = repmat(u_peg_Pa / eng.bar, numel(CaVec), 1);
        errPartsRun(r).arohr_pLoc  = arohrContrib.pLoc;
        errPartsRun(r).arohr_peg   = arohrContrib.peg;
        errPartsRun(r).arohr_theta = arohrContrib.theta;
    end

    results(c).name        = char(caseNames(c));
    results(c).label       = cs.label;
    results(c).SOI         = SOI_vec;
    results(c).CaVec       = CaVec;
    results(c).pMeanBar    = pMeanBar;
    results(c).pBand95Bar  = pBand95Bar;
    results(c).aROHR       = aROHR_all;
    results(c).arohrBand95 = arohrBand95;
    results(c).CA50        = CA50_vec;
    results(c).errParts    = errPartsRun;
end

%% ========================================================================
%% CONSOLE SUMMARY: DOMINANT ERROR CONTRIBUTIONS (1-SIGMA)
%% ========================================================================
fprintf('\n=== PRESSURE & aROHR DOMINANT 1-SIGMA ERROR SOURCES (SOI = %.1f deg BTDC) ===\n', targetSOI);
for c = 1:nCases
    res = results(c);
    idx = find(abs(res.SOI - targetSOI) < 1e-6, 1);
    if isempty(idx)
        continue;
    end
    ep = res.errParts(idx);

    [~, iPmax] = max(res.pMeanBar(:, idx));
    pVals = [ep.p_cyc_bar(iPmax), ep.p_sens_bar(iPmax), ep.p_peg_bar(iPmax)];
    pNames = ["cyclic SE", "sensor/DAQ", "pegging"];
    [pMaxErr, iPdom] = max(pVals);

    [~, iRmax] = max(res.aROHR(:, idx));
    rVals = [ep.arohr_pLoc(iRmax), ep.arohr_peg(iRmax), ep.arohr_theta(iRmax)];
    rNames = ["local p (SE+sens)", "pegging offset", "crank angle (theta)"];
    [rMaxErr, iRdom] = max(rVals);

    fprintf('[%s] Pressure @ %.1f bar (CA %.1f deg): dominant = %s (%.4f bar) | SE=%.4f, sens=%.4f, peg=%.4f\n', ...
        res.name, res.pMeanBar(iPmax, idx), res.CaVec(iPmax), pNames(iPdom), pMaxErr, ...
        pVals(1), pVals(2), pVals(3));

    fprintf('[%s] aROHR @ %.2f J/CA (CA %.1f deg): dominant = %s (%.3f J/CA) | pLoc=%.3f, peg=%.3f, theta=%.3f\n', ...
        res.name, res.aROHR(iRmax, idx), res.CaVec(iRmax), rNames(iRdom), rMaxErr, ...
        rVals(1), rVals(2), rVals(3));
end

%% ========================================================================
%% PLOTTING
%% ========================================================================
fig = figure('Name', 'Pressure and aROHR', 'Position', [100 100 1200 680]);
tg  = uitabgroup(fig);
nErrPts = 4;

for c = 1:nCases
    res = results(c);
    tab = uitab(tg, 'Title', res.name);
    tl  = tiledlayout(tab, 1, 2, 'Padding', 'compact', 'TileSpacing', 'compact');
    title(tl, {char(res.name), 'Pressure & aROHR Across SOI (~95% Error Bars)'}, 'FontWeight', 'bold');

    nSOI = numel(res.SOI);
    cols = lines(nSOI);

    axP = nexttile(tl);
    hold(axP, 'on');
    xlimP = [-40 60];
    for r = 1:nSOI
        plot(axP, res.CaVec, res.pMeanBar(:, r), 'LineWidth', 1.6, 'Color', cols(r, :), ...
            'DisplayName', sprintf('SOI = %.1f° BTDC', res.SOI(r)));
        plotSubsampledErrorBars(axP, res.CaVec, res.pMeanBar(:, r), res.pBand95Bar(:, r), ...
            xlimP, nErrPts, cols(r, :), r, nSOI);
    end
    xlim(axP, xlimP);
    xlabel(axP, 'Crank angle CA [deg]');
    ylabel(axP, 'p [bar]');
    title(axP, 'In-Cylinder Pressure');
    grid(axP, 'on');
    legend(axP, 'Location', 'northeast');

    axR = nexttile(tl);
    hold(axR, 'on');
    xlimR = [-20 50];
    for r = 1:nSOI
        plot(axR, res.CaVec, res.aROHR(:, r), 'LineWidth', 1.6, 'Color', cols(r, :), ...
            'DisplayName', sprintf('SOI = %.1f° BTDC (CA50 = %.1f°)', res.SOI(r), res.CA50(r)));
        plotSubsampledErrorBars(axR, res.CaVec, res.aROHR(:, r), res.arohrBand95(:, r), ...
            xlimR, nErrPts, cols(r, :), r, nSOI);
    end
    xlim(axR, xlimR);
    xlabel(axR, 'Crank angle CA [deg]');
    ylabel(axR, 'aROHR [J/CA]');
    title(axR, 'Apparent Rate of Heat Release');
    grid(axR, 'on');
    legend(axR, 'Location', 'northeast');
end

tabCmp = uitab(tg, 'Title', sprintf('SOI %.0f° Comparison', targetSOI));
tlCmp  = tiledlayout(tabCmp, 1, 2, 'Padding', 'compact', 'TileSpacing', 'compact');
title(tlCmp, sprintf('Comparison at SOI = %.1f° BTDC (~95%% Error Bars)', targetSOI), 'FontWeight', 'bold');

axCmpP = nexttile(tlCmp);
axCmpR = nexttile(tlCmp);
hold(axCmpP, 'on');
hold(axCmpR, 'on');
cmpCols = lines(nCases);
xlimP   = [-40 60];
xlimR   = [-20 50];

for c = 1:nCases
    res = results(c);
    idx = find(abs(res.SOI - targetSOI) < 1e-6, 1);
    if isempty(idx)
        warning('SOI %.1f not found in %s.', targetSOI, caseNames(c));
        continue;
    end

    dispLabel = char(caseNames(c));
    plot(axCmpP, res.CaVec, res.pMeanBar(:, idx), 'LineWidth', 2.0, 'Color', cmpCols(c, :), ...
        'DisplayName', dispLabel);
    plotSubsampledErrorBars(axCmpP, res.CaVec, res.pMeanBar(:, idx), res.pBand95Bar(:, idx), ...
        xlimP, nErrPts, cmpCols(c, :), c, nCases);

    plot(axCmpR, res.CaVec, res.aROHR(:, idx), 'LineWidth', 2.0, 'Color', cmpCols(c, :), ...
        'DisplayName', dispLabel);
    plotSubsampledErrorBars(axCmpR, res.CaVec, res.aROHR(:, idx), res.arohrBand95(:, idx), ...
        xlimR, nErrPts, cmpCols(c, :), c, nCases);
end

xlim(axCmpP, xlimP);
xlabel(axCmpP, 'Crank angle CA [deg]');
ylabel(axCmpP, 'p [bar]');
title(axCmpP, sprintf('Pressure at SOI %.1f° BTDC', targetSOI));
grid(axCmpP, 'on');
lgdP = legend(axCmpP, 'Location', 'northeast', 'Interpreter', 'none');
lgdP.ItemTokenSize = [15, 18];

xlim(axCmpR, xlimR);
xlabel(axCmpR, 'Crank angle CA [deg]');
ylabel(axCmpR, 'aROHR [J/CA]');
title(axCmpR, sprintf('aROHR at SOI %.1f° BTDC', targetSOI));
grid(axCmpR, 'on');
lgdR = legend(axCmpR, 'Location', 'northeast', 'Interpreter', 'none');
lgdR.ItemTokenSize = [15, 18];

function [u_arohr, parts] = arohr_error_breakdown(CaVec, pMean_Pa, u_p_loc_Pa, u_peg_Pa, u_theta_deg, slowIn, fuelName, eng)
    base_arohr = compute_arohr_trace(CaVec, pMean_Pa, slowIn, fuelName, eng);
    parts = struct( ...
        'pLoc',  zeros(size(base_arohr)), ...
        'peg',   zeros(size(base_arohr)), ...
        'theta', zeros(size(base_arohr)));

    h_p      = max(1e-3 * eng.bar, 1e-3 * u_p_loc_Pa);
    r_pPlus  = compute_arohr_trace(CaVec, pMean_Pa + h_p, slowIn, fuelName, eng);
    r_pMinus = compute_arohr_trace(CaVec, pMean_Pa - h_p, slowIn, fuelName, eng);
    sens_p   = (r_pPlus - r_pMinus) ./ (2 * h_p);
    parts.pLoc = abs(sens_p .* u_p_loc_Pa);

    if u_peg_Pa > 0
        h_peg      = max(1e-3 * eng.bar, 0.05 * u_peg_Pa);
        r_pegPlus  = compute_arohr_trace(CaVec, pMean_Pa + h_peg, slowIn, fuelName, eng);
        r_pegMinus = compute_arohr_trace(CaVec, pMean_Pa - h_peg, slowIn, fuelName, eng);
        sens_peg   = (r_pegPlus - r_pegMinus) ./ (2 * h_peg);
        parts.peg  = abs(sens_peg .* u_peg_Pa);
    end

    if u_theta_deg > 0
        h_th        = max(1e-4, 0.05 * u_theta_deg);
        r_thPlus    = compute_arohr_trace(CaVec + h_th, pMean_Pa, slowIn, fuelName, eng);
        r_thMinus   = compute_arohr_trace(CaVec - h_th, pMean_Pa, slowIn, fuelName, eng);
        sens_th     = (r_thPlus - r_thMinus) ./ (2 * h_th);
        parts.theta = abs(sens_th .* u_theta_deg);
    end

    u_arohr = sqrt(parts.pLoc.^2 + parts.peg.^2 + parts.theta.^2);
end

function arohr = compute_arohr_trace(ca, p_pa, slowIn, fuelName, eng)
    V        = cylinder_volume(ca, eng.Cyl);
    dpdCa    = gradient(p_pa, eng.CaResolution);
    dVdCa    = gradient(V, eng.CaResolution);
    gamma_CA = gamma_profile(ca, p_pa, V, slowIn, fuelName, eng);
    arohr    = (gamma_CA ./ (gamma_CA - 1)) .* p_pa .* dVdCa + ...
               (1 ./ (gamma_CA - 1)) .* V .* dpdCa;
end

function plotSubsampledErrorBars(ax, x, y, halfWidth, xLim, nPts, col, seriesIdx, nSeries)
    x  = x(:);
    y  = y(:);
    hw = abs(halfWidth(:));

    inWindow = isfinite(x) & isfinite(y) & isfinite(hw) & (x >= xLim(1)) & (x <= xLim(2));
    xw  = x(inWindow);
    yw  = y(inWindow);
    hww = hw(inWindow);
    if numel(xw) < nPts
        return;
    end

    baseFracs = linspace(0.15, 0.85, nPts);
    if nSeries > 1
        step   = (0.85 - 0.15) / (nPts * nSeries);
        offset = (seriesIdx - (nSeries + 1)/2) * step;
        fracs  = baseFracs + offset;
    else
        fracs = baseFracs;
    end

    xTargets = xLim(1) + fracs * (xLim(2) - xLim(1));
    idxPick  = zeros(1, nPts);
    for k = 1:nPts
        [~, idxPick(k)] = min(abs(xw - xTargets(k)));
    end
    idxPick = unique(idxPick, 'stable');

    errorbar(ax, xw(idxPick), yw(idxPick), hww(idxPick), ...
        'LineStyle', 'none', 'Marker', 'o', 'MarkerSize', 4.5, ...
        'MarkerFaceColor', col, 'Color', col, 'LineWidth', 1.2, ...
        'CapSize', 6, 'HandleVisibility', 'off');
end