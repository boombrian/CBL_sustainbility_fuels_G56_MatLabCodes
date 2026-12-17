clear; clc; close all;

scriptDir = fileparts(mfilename('fullpath'));
repoRoot  = fileparts(scriptDir);
addpath(genpath(scriptDir));

%% ========================================================================
%% CASE SELECTION & SPECS
%% ========================================================================
caseNames = ["DIESEL_IMEP1500", "DIESEL_IMEP3000", "DIESEL_IMEP4500"];

eng   = engine_constants();
uSpec = uncertainty_specs();

u_pint_Pa = uSpec.u_pint_bar * eng.bar;
u_X_NOx   = uSpec.u_res_ppm     * eng.ppm;
u_X_HC    = uSpec.u_res_hc_ppm  * eng.ppm;
u_X_CO2   = uSpec.u_res_volperc * eng.volperc;
u_X_CO    = uSpec.u_res_volperc * eng.volperc;

nCases  = numel(caseNames);
cases   = cell(1, nCases);
emStats = cell(1, nCases);
for c = 1:nCases
    cases{c} = get_case(caseNames(c), repoRoot);
end

%% ========================================================================
%% COMPUTE EMISSIONS (~95% CI OF MEAN + SEPARATE 1-SIGMA PARTS)
%% ========================================================================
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

    ep.sem_NOx = zeros(1, Nruns); ep.uX_NOx = zeros(1, Nruns); ep.uPi_NOx = zeros(1, Nruns); ep.uTot_NOx = zeros(1, Nruns);
    ep.sem_CO2 = zeros(1, Nruns); ep.uX_CO2 = zeros(1, Nruns); ep.uPi_CO2 = zeros(1, Nruns); ep.uTot_CO2 = zeros(1, Nruns);
    ep.sem_CO  = zeros(1, Nruns); ep.uX_CO  = zeros(1, Nruns); ep.uPi_CO  = zeros(1, Nruns); ep.uTot_CO  = zeros(1, Nruns);
    ep.sem_HC  = zeros(1, Nruns); ep.uX_HC  = zeros(1, Nruns); ep.uPi_HC  = zeros(1, Nruns); ep.uTot_HC  = zeros(1, Nruns);
    ep.sem_FSN = zeros(1, Nruns); ep.uRes_FSN = zeros(1, Nruns); ep.uTot_FSN = zeros(1, Nruns);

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
        P_i     = W_i * eng.N / (60 * eng.n_R);
        Pi_mean = mean(P_i, 'omitnan');

        % Systematic 1-sigma pressure-chain uncertainty on mean indicated power u_Pi
        pMean_Pa  = mean(p_clean, 2);
        pSD_Pa    = std(p_clean, 0, 2);
        u_cyc_BDC = pSD_Pa(idx_BDC) / sqrt(Ncycles);
        u_peg_Pa  = sqrt(u_pint_Pa^2 + u_cyc_BDC^2);
        u_sens_Pa = pressure_error(pMean_Pa ./ eng.bar, uSpec) .* eng.bar;
        u_psys_Pa = sqrt(u_sens_Pa.^2 + u_peg_Pa^2);

        W_plus  = trapz(Vloop, [pMean_Pa + u_psys_Pa; pMean_Pa(1) + u_psys_Pa(1)]);
        W_minus = trapz(Vloop, [pMean_Pa - u_psys_Pa; pMean_Pa(1) - u_psys_Pa(1)]);
        u_Pi    = abs(W_plus - W_minus) / 2 * eng.N / (60 * eng.n_R);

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

        [uTot_NOx, cNOx] = gas_1sig_parts(X_NOx, isNOx_cyc, mdot_air, mdot_f, Pi_mean, eng.M_NO2, eng.M_exh, eng.toGkWh, u_X_NOx, u_Pi, Ncycles);
        [uTot_CO2, cCO2] = gas_1sig_parts(X_CO2, isCO2_cyc, mdot_air, mdot_f, Pi_mean, eng.M_CO2, eng.M_exh, eng.toGkWh, u_X_CO2, u_Pi, Ncycles);
        [uTot_CO,  cCO]  = gas_1sig_parts(X_CO,  isCO_cyc,  mdot_air, mdot_f, Pi_mean, eng.M_CO,  eng.M_exh, eng.toGkWh, u_X_CO,  u_Pi, Ncycles);
        [uTot_HC,  cHC]  = gas_1sig_parts(X_HC,  isHC_cyc,  mdot_air, mdot_f, Pi_mean, eng.M_HC,  eng.M_exh, eng.toGkWh, u_X_HC,  u_Pi, Ncycles);

        s.SOI(r)       = soi;
        s.isNOx(r)     = mean(isNOx_cyc, 'omitnan');
        s.isNOx_err(r) = tCrit * uTot_NOx;

        s.isCO2(r)     = mean(isCO2_cyc, 'omitnan');
        s.isCO2_err(r) = tCrit * uTot_CO2;

        s.isCO(r)      = mean(isCO_cyc,  'omitnan');
        s.isCO_err(r)  = tCrit * uTot_CO;

        s.isHC(r)      = mean(isHC_cyc,  'omitnan');
        s.isHC_err(r)  = tCrit * uTot_HC;

        s.isCO2e(r)     = eng.GWP_CO2 * s.isCO2(r) + eng.GWP_HC * s.isHC(r) + eng.GWP_CO * s.isCO(r);
        s.isCO2e_err(r) = sqrt((eng.GWP_CO2 * s.isCO2_err(r))^2 + ...
                               (eng.GWP_HC  * s.isHC_err(r))^2  + ...
                               (eng.GWP_CO  * s.isCO_err(r))^2);

        fsn_n   = sum(isfinite(FSN_val));
        fsn_sem = 0;
        if fsn_n > 1
            fsn_sem = std(FSN_val, 'omitnan') / sqrt(fsn_n);
        end
        uTot_FSN     = sqrt(fsn_sem^2 + uSpec.u_res_FSN^2);
        s.FSN(r)     = mean(FSN_val, 'omitnan');
        s.FSN_err(r) = tCrit * uTot_FSN;

        ep.sem_NOx(r) = cNOx.sem; ep.uX_NOx(r) = cNOx.uX; ep.uPi_NOx(r) = cNOx.uPi; ep.uTot_NOx(r) = uTot_NOx;
        ep.sem_CO2(r) = cCO2.sem; ep.uX_CO2(r) = cCO2.uX; ep.uPi_CO2(r) = cCO2.uPi; ep.uTot_CO2(r) = uTot_CO2;
        ep.sem_CO(r)  = cCO.sem;  ep.uX_CO(r)  = cCO.uX;  ep.uPi_CO(r)  = cCO.uPi;  ep.uTot_CO(r)  = uTot_CO;
        ep.sem_HC(r)  = cHC.sem;  ep.uX_HC(r)  = cHC.uX;  ep.uPi_HC(r)  = cHC.uPi;  ep.uTot_HC(r)  = uTot_HC;
        ep.sem_FSN(r) = fsn_sem;  ep.uRes_FSN(r) = uSpec.u_res_FSN; ep.uTot_FSN(r) = uTot_FSN;
    end

    s.errParts = ep;
    emStats{c} = s;
end

%% ========================================================================
%% CONSOLE SUMMARY: DOMINANT EMISSIONS 1-SIGMA ERROR SOURCES
%% ========================================================================
fprintf('\n=== EMISSIONS DOMINANT 1-SIGMA ERROR SOURCES (WORST SOI RUN PER CASE) ===\n');
speciesList = {
    'NOx', 'isNOx', 'sem_NOx', 'uX_NOx',  'uPi_NOx',  'g/kWhr';
    'CO2', 'isCO2', 'sem_CO2', 'uX_CO2',  'uPi_CO2',  'g/kWhr';
    'CO',  'isCO',  'sem_CO',  'uX_CO',   'uPi_CO',   'g/kWhr';
    'HC',  'isHC',  'sem_HC',  'uX_HC',   'uPi_HC',   'g/kWhr';
    'FSN', 'FSN',   'sem_FSN', 'uRes_FSN','',         '-'
};

for c = 1:nCases
    st = emStats{c};
    ep = st.errParts;
    for k = 1:size(speciesList, 1)
        spName  = speciesList{k, 1};
        meanVec = st.(speciesList{k, 2});
        semVec  = ep.(speciesList{k, 3});
        resVec  = ep.(speciesList{k, 4});
        piField = speciesList{k, 5};
        unitStr = speciesList{k, 6};

        if isempty(piField)
            srcVals  = [semVec; resVec];
            srcNames = ["cyclic SE", "display res"];
        else
            piVec    = ep.(piField);
            srcVals  = [semVec; resVec; piVec];
            srcNames = ["cyclic SE", "display res", "mean power P_i"];
        end

        totByRun = sqrt(sum(srcVals.^2, 1, 'omitnan'));
        [~, rWorst] = max(totByRun);
        [domVal, iDom] = max(srcVals(:, rWorst));

        if isempty(piField)
            fprintf('[%s | %-3s @ SOI %.1f deg] mean=%.4g %s | dom=%s (%.4g) | SE=%.4g, res=%.4g\n', ...
                caseNames(c), spName, st.SOI(rWorst), meanVec(rWorst), unitStr, ...
                srcNames(iDom), domVal, srcVals(1, rWorst), srcVals(2, rWorst));
        else
            fprintf('[%s | %-3s @ SOI %.1f deg] mean=%.4g %s | dom=%s (%.4g) | SE=%.4g, res=%.4g, Pi=%.4g\n', ...
                caseNames(c), spName, st.SOI(rWorst), meanVec(rWorst), unitStr, ...
                srcNames(iDom), domVal, srcVals(1, rWorst), srcVals(2, rWorst), srcVals(3, rWorst));
        end
    end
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
title(tl, 'Emissions vs. Start of Injection (Mean \pm ~95% CI)', 'FontWeight', 'bold');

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

function [uTot, cParts] = gas_1sig_parts(X_gas, isX_cyc, mdot_air, mdot_f, Pi_mean, M_gas, M_exh, toGkWh, u_X_gas, u_Pi, Ncycles)
    sem = std(isX_cyc, 'omitnan') / sqrt(Ncycles);
    if ~isfinite(X_gas) || ~isfinite(Pi_mean) || Pi_mean == 0
        uX  = NaN;
        uPi = NaN;
    else
        mdot_exh = mdot_air + mdot_f;
        isX_mean = (X_gas * (M_gas / M_exh) * mdot_exh) / Pi_mean * toGkWh;
        s_X      = ((M_gas / M_exh) * (mdot_exh / Pi_mean)) * toGkWh;
        s_Pi     = -isX_mean / Pi_mean;
        uX       = abs(s_X * u_X_gas);
        uPi      = abs(s_Pi * u_Pi);
    end
    cParts = struct('sem', sem, 'uX', uX, 'uPi', uPi);
    uTot   = sqrt(sem^2 + uX^2 + uPi^2);
end