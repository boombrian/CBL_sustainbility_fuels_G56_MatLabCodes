clear; clc; close all;

scriptDir = fileparts(mfilename('fullpath'));
repoRoot  = fileparts(scriptDir);
addpath(scriptDir, fullfile(scriptDir, 'Helper Functions'));

%% ========================================================================
%% CASE SELECTION (Call get_case as many times as needed)
%% ========================================================================
caseNames = ["HVO_IMEP2000", "OME25_IMEP2000"];
% Add more case names to the array above as needed

nCases = numel(caseNames);
cases  = cell(1, nCases);
for c = 1:nCases
    cases{c} = get_case(caseNames(c), repoRoot);
end

%% ========================================================================
%% IDEAL CYCLE ASSUMPTIONS (Defined once; gamma = 1.35 for ideal & actual)
%% ========================================================================
eng = engine_constants();

assump.gamma       = eng.gamma; % [-] constant specific heat ratio
assump.cp          = eng.cp;    % [J/(kg*K)]
assump.R           = eng.R;     % [J/(kg*K)]
assump.useMeasT1   = true;      % true -> intake temp from slowdaq col 2 [°C -> K]
assump.T1_fallback = 300;       % [K]
assump.useMeasP1   = true;      % true -> intake pressure from slowdaq col 4 [bar -> Pa]
assump.p1_fallback = eng.bar;   % [Pa]
assump.nCurvePts   = 100;       % [-] points along isentropic branches

%% ========================================================================
%% COMPUTE & PLOT IDEAL CYCLE VS. COMBINED SOIs PER IMEP (LINEAR, cm^3, bar)
%% ========================================================================
fig = figure('Name', 'Ideal Diesel Cycle vs. Combined SOIs', 'Position', [100 100 1200 620]);
tl  = tiledlayout(fig, 1, nCases, 'Padding', 'compact', 'TileSpacing', 'compact');
title(tl, sprintf('Ideal Diesel Cycle vs. Combined SOIs (\\gamma = %.2f)', assump.gamma), 'FontWeight', 'bold');

for c = 1:nCases
    cs    = cases{c};
    props = ideal_properties(cs.fuelName);
    Nruns = size(cs.runs, 1);

    pCombSum  = zeros(eng.NptsPerCycle, 1);
    IMEP_runs = zeros(1, Nruns);
    Q_in_runs = zeros(1, Nruns);
    T1_runs   = zeros(1, Nruns);
    p1_runs   = zeros(1, Nruns);
    V_ref     = [];

    for r = 1:Nruns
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
        mdot_f = mean(slowIn(:, 1), 'omitnan') * eng.g;      % Col 1: [g/s]
        T_int  = mean(slowIn(:, 2), 'omitnan') + 273.15; % Col 2: [°C -> K]
        p_int  = mean(slowIn(:, 4), 'omitnan') * eng.bar;  % Col 4: [bar -> Pa]
        if ~isfinite(p_int)
            p_int = cs.p_int;
        end

        [~, idx_BDC] = min(abs(CaVec - (-180)));
        p_pegged     = p_raw + (p_int - mean(p_raw(idx_BDC, :)));
        p_clean      = sgolayfilt(p_pegged, eng.polyOrder, eng.frameLen, [], 1);

        V = cylinder_volume(CaVec, eng.Cyl);
        if isempty(V_ref)
            V_ref = V;
        end

        Vloop = [V; V(1)];
        W_i   = zeros(1, Ncycles);
        for j = 1:Ncycles
            W_i(j) = trapz(Vloop, [p_clean(:, j); p_clean(1, j)]);
        end

        m_f_cyc = mdot_f * (60 * eng.n_R) / eng.N;

        pCombSum     = pCombSum + mean(p_clean, 2);
        IMEP_runs(r) = mean(W_i / eng.Vd) / eng.bar;
        Q_in_runs(r) = m_f_cyc * props.LHV;
        T1_runs(r)   = T_int;
        p1_runs(r)   = p_int;
    end

    pCombBar  = (pCombSum / Nruns) / eng.bar;
    Q_in_mean = mean(Q_in_runs, 'omitnan');

    if assump.useMeasT1 && any(isfinite(T1_runs))
        T1 = mean(T1_runs, 'omitnan');
    else
        T1 = assump.T1_fallback;
    end

    if assump.useMeasP1 && any(isfinite(p1_runs))
        p1 = mean(p1_runs, 'omitnan');
    else
        p1 = assump.p1_fallback;
    end

    ideal = ideal_diesel_cycle(eng.Cyl, p1, T1, Q_in_mean, assump.gamma, assump.cp, assump.R);

    V1 = ideal.states.V(1); P1_bar = ideal.states.P(1) / eng.bar;
    V2 = ideal.states.V(2);
    V3 = ideal.states.V(3); P3_bar = ideal.states.P(3) / eng.bar;
    V4 = ideal.states.V(4);

    V_12     = linspace(V1, V2, assump.nCurvePts);
    P_12_bar = P1_bar * (V1 ./ V_12) .^ assump.gamma;

    V_34     = linspace(V3, V4, assump.nCurvePts);
    P_34_bar = P3_bar * (V3 ./ V_34) .^ assump.gamma;

    V_ideal_cm3 = [V_12, V3, V_34, V1] / eng.cm3;
    P_ideal_bar = [P_12_bar, P3_bar, P_34_bar, P1_bar];

    ax = nexttile(tl);
    set(ax, 'XScale', 'linear', 'YScale', 'linear');
    hold(ax, 'on');
    plot(ax, V_ref / eng.cm3, pCombBar, 'LineWidth', 1.8, ...
        'DisplayName', sprintf('%s (Combined SOIs)', caseNames(c)));
    plot(ax, V_ideal_cm3, P_ideal_bar, '--', 'LineWidth', 2.0, ...
        'DisplayName', sprintf('Ideal Diesel (\\eta = %.1f%%)', ideal.eta * 100));
    xlabel(ax, 'V [cm^3]');
    ylabel(ax, 'p [bar]');
    title(ax, {char(caseNames(c)), sprintf('(%s) T_1 = %.1f K, p_1 = %.2f bar', cs.fuelName, T1, p1 / eng.bar)});
    grid(ax, 'on');
    legend(ax, 'Location', 'northeast', 'Interpreter', 'none');
end 