clear; clc; close all;

scriptDir = fileparts(mfilename('fullpath'));
repoRoot  = fileparts(scriptDir);
addpath(genpath(scriptDir));

%% ========================================================================
%% CASE SELECTION & SPECS
%% ========================================================================
caseNames = ["HVO_IMEP2000", "OME25_IMEP2000"];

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
%% COMPUTE EMISSIONS (~95% CI OF MEAN)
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
        mdot_f   = mean(slowIn(:, 1), 'omitnan') * eng.g;
        p_int    = mean(slowIn(:, 4), 'omitnan') * eng.bar;
        mdot_air = mean(slowIn(:, 5), 'omitnan') * eng.g;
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
            FSN_val = NaN; X_CO = NaN; X_CO2 = NaN; X_HC = NaN; X_NOx = NaN;
        end

        mdot_exh  = mdot_air + mdot_f;
        isNOx_cyc = (X_NOx * (eng.M_NO2 / eng.M_exh) * mdot_exh) ./ P_i * eng.toGkWh;
        isCO2_cyc = (X_CO2 * (eng.M_CO2 / eng.M_exh) * mdot_exh) ./ P_i * eng.toGkWh;
        isCO_cyc  = (X_CO  * (eng.M_CO  / eng.M_exh) * mdot_exh) ./ P_i * eng.toGkWh;
        isHC_cyc  = (X_HC  * (eng.M_HC  / eng.M_exh) * mdot_exh) ./ P_i * eng.toGkWh;

        sem_NOx = std(isNOx_cyc, 'omitnan') / sqrt(Ncycles);
        sem_CO2 = std(isCO2_cyc, 'omitnan') / sqrt(Ncycles);
        sem_CO  = std(isCO_cyc,  'omitnan') / sqrt(Ncycles);
        sem_HC  = std(isHC_cyc,  'omitnan') / sqrt(Ncycles);

        u_sys_NOx = emissions_error(X_NOx, mdot_air, mdot_f, Pi_mean, eng.M_NO2, eng.M_exh, eng.toGkWh, u_X_NOx, u_Pi);
        u_sys_CO2 = emissions_error(X_CO2, mdot_air, mdot_f, Pi_mean, eng.M_CO2, eng.M_exh, eng.toGkWh, u_X_CO2, u_Pi);
        u_sys_CO  = emissions_error(X_CO,  mdot_air, mdot_f, Pi_mean, eng.M_CO,  eng.M_exh, eng.toGkWh, u_X_CO,  u_Pi);
        u_sys_HC  = emissions_error(X_HC,  mdot_air, mdot_f, Pi_mean, eng.M_HC,  eng.M_exh, eng.toGkWh, u_X_HC,  u_Pi);

        s.SOI(r)       = soi;
        s.isNOx(r)     = mean(isNOx_cyc, 'omitnan');
        s.isNOx_err(r) = tCrit * sqrt(sem_NOx^2 + u_sys_NOx^2);

        s.isCO2(r)     = mean(isCO2_cyc, 'omitnan');
        s.isCO2_err(r) = tCrit * sqrt(sem_CO2^2 + u_sys_CO2^2);

        s.isCO(r)      = mean(isCO_cyc,  'omitnan');
        s.isCO_err(r)  = tCrit * sqrt(sem_CO^2  + u_sys_CO^2);

        s.isHC(r)      = mean(isHC_cyc,  'omitnan');
        s.isHC_err(r)  = tCrit * sqrt(sem_HC^2  + u_sys_HC^2);

        s.isCO2e(r)     = eng.GWP_CO2 * s.isCO2(r) + eng.GWP_HC * s.isHC(r) + eng.GWP_CO * s.isCO(r);
        s.isCO2e_err(r) = sqrt((eng.GWP_CO2 * s.isCO2_err(r))^2 + ...
                               (eng.GWP_HC  * s.isHC_err(r))^2  + ...
                               (eng.GWP_CO  * s.isCO_err(r))^2);

        fsn_n   = sum(isfinite(FSN_val));
        fsn_sem = 0;
        if fsn_n > 1
            fsn_sem = std(FSN_val, 'omitnan') / sqrt(fsn_n);
        end
        s.FSN(r)     = mean(FSN_val, 'omitnan');
        s.FSN_err(r) = tCrit * sqrt(fsn_sem^2 + uSpec.u_res_FSN^2);
    end
    emStats{c} = s;
end

%% ========================================================================
%% PLOTTING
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
            'MarkerSize', 5, 'CapSize', 5, 'DisplayName', caseNames(c));
    end
    xlabel(ax, 'SOI [deg BTDC]');
    ylabel(ax, fields{k, 3});
    title(ax, fields{k, 4});
    grid(ax, 'on');
    legend(ax, 'Location', 'best', 'Interpreter', 'none');
end