function gamma_CA = gamma_profile(CaVec, pMean, V, slowIn, fuelName, eng)
%GAMMA_PROFILE Evaluates variable gamma(CA) = cp(CA)/cv(CA) using NASA polynomials.

    global Runiv
    Runiv = 8.314472; % [J/(mol*K)] required by 4EB00 CpNasa

    persistent Sp
    if isempty(Sp)
        nasaFile = which('NasaThermalDatabase.mat');
        if isempty(nasaFile)
            error('gamma_profile:MissingDB', 'NasaThermalDatabase.mat not found on path.');
        end
        loaded = load(nasaFile);
        Sp = loaded.Sp;
    end

    % 1. Extract mass flows & intake state from slowIn (with fallbacks)
    mdot_f   = NaN; T_int = 300; p_int = 1.0e5; mdot_air = NaN;
    if ~isempty(slowIn)
        mdot_f   = mean(slowIn(:, 1), 'omitnan') * eng.g;      % [kg/s]
        T_int    = mean(slowIn(:, 2), 'omitnan') + 273.15;     % [K]
        p_int    = mean(slowIn(:, 4), 'omitnan') * eng.bar;    % [Pa]
        mdot_air = mean(slowIn(:, 5), 'omitnan') * eng.g;      % [kg/s]
    end
    if ~isfinite(T_int), T_int = 300; end
    if ~isfinite(p_int), p_int = 1.0e5; end

    cycTime = (60 * eng.n_R) / eng.N;
    if isfinite(mdot_air) && mdot_air > 0
        m_air = mdot_air * cycTime;
    else
        m_air = (p_int * max(V)) / (eng.R * T_int); % Ideal gas fallback at BDC
    end
    m_fuel = 0;
    if isfinite(mdot_f) && mdot_f > 0
        m_fuel = mdot_f * cycTime;
    end
    m_tot = m_air + m_fuel;

    % 2. Bulk cylinder temperature T(CA) [K], clamped to valid NASA range
    T_CA = (pMean .* V) ./ (m_tot * eng.R);
    T_CA = min(max(T_CA, 250), 3500);

    % 3. First-pass constant-gamma aROHR to get burned mass fraction xb(CA) in [0, 1]
    dpdCa = gradient(pMean, eng.CaResolution);
    dVdCa = gradient(V, eng.CaResolution);
    g0    = eng.gamma;
    a0    = (g0 / (g0 - 1)) * pMean .* dVdCa + (1 / (g0 - 1)) * V .* dpdCa;

    xb = zeros(size(CaVec));
    idxComb = find(CaVec >= -30 & CaVec <= 60);
    Q_cum   = cumtrapz(CaVec(idxComb), max(a0(idxComb), 0));
    if Q_cum(end) > 0
        xb(idxComb) = Q_cum / Q_cum(end);
    end
    xb(CaVec > 60) = 1;

    % 4. Fuel C-H-O atoms (per mole fuel) & lean combustion stoichiometry
    switch upper(strtrim(string(fuelName)))
        case "HVO",        C = 16;   H = 34;   O = 0;   % Paraffinic C16H34
        case "OME25",      C = 12.6; H = 26.8; O = 1.1; % 75% Diesel + 25% OME3-5
        case "OME125",     C = 13.5; H = 28.6; O = 0.55;% 87.5% Diesel + 12.5% OME
        case "OME928",     C = 4.0;  H = 10.0; O = 3.0; % OME3-5 blend
        otherwise,         C = 14.4; H = 24.9; O = 0;   % Standard Diesel
    end
    M_fuel = (12.011*C + 1.008*H + 15.999*O) * 1e-3; % [kg/mol]
    n_fuel = m_fuel / M_fuel;
    n_O2_0 = (m_air / 0.02897) * 0.2095;
    n_N2_0 = (m_air / 0.02897) * 0.7905;

    % Unburned vs. Burned molar amounts [mol]
    O2_req = C + H/4 - O/2;
    n_unb  = [n_N2_0, n_O2_0, 0, 0];
    n_brn  = [n_N2_0, max(n_O2_0 - n_fuel*O2_req, 0), n_fuel*C, n_fuel*(H/2)];

    % 5. Find species indices in Sp and evaluate NASA Cp & Cv
    spNames = string({Sp.Name});
    targets = ["N2", "O2", "CO2", "H2O"];
    idxSp   = zeros(1, 4);
    for s = 1:4
        hit = find(strcmpi(strtrim(spNames), targets(s)), 1);
        if isempty(hit)
            error('gamma_profile:MissingSpecies', 'Species %s not found in Sp.', targets(s));
        end
        idxSp(s) = hit;
    end

    gamma_CA = zeros(size(CaVec));
    for k = 1:numel(CaVec)
        n_mix = (1 - xb(k)) * n_unb + xb(k) * n_brn;
        X_mix = n_mix / sum(n_mix);
        cpU_sp = zeros(1, 4);
        for s = 1:4
            [~, cpU_sp(s)] = CpNasa(T_CA(k), Sp(idxSp(s)));
        end
        cpU_mix = sum(X_mix .* cpU_sp);
        gamma_CA(k) = cpU_mix / (cpU_mix - 1);
    end
end