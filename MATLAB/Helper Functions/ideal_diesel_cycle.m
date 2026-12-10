function ideal = ideal_diesel_cycle(Cyl, p1, T1, Q_in, gamma, cp, R)
%IDEAL_DIESEL_CYCLE Computes a cold-air-standard ideal Diesel cycle
% including constant-pressure exhaust and intake gas exchange at p1.

arguments (Input)
    Cyl (1,1) struct
    p1 (1,1) double
    T1 (1,1) double
    Q_in (1,1) double
    gamma (1,1) double = 1.4
    cp (1,1) double = 1005
    R (1,1) double = 287
end

arguments (Output)
    ideal (1,1) struct
end

    tdcAngle = 0;
    if isfield(Cyl, 'TDCangle') && ~isempty(Cyl.TDCangle)
        tdcAngle = Cyl.TDCangle;
    end

    % Geometry from cylinder_volume [m^3]
    V1 = cylinder_volume(tdcAngle + 180, Cyl); % BDC (state 1)
    V2 = cylinder_volume(tdcAngle, Cyl);       % TDC (state 2)
    Vd = V1 - V2;
    rc = V1 / V2;

    % Trapped gas mass at state 1 [kg] and cv [J/(kg*K)]
    m  = (p1 * V1) / (R * T1);
    cv = cp / gamma;

    % 1 -> 2: Isentropic compression
    P2 = p1 * (rc^gamma);
    T2 = T1 * (rc^(gamma - 1));

    % 2 -> 3: Constant-pressure heat addition
    P3 = P2;
    T3 = T2 + Q_in / (m * cp);
    V3 = V2 * (T3 / T2);

    % 3 -> 4: Isentropic expansion to BDC
    V4 = V1;
    P4 = P3 * ((V3 / V4)^gamma);
    T4 = T3 * ((V3 / V4)^(gamma - 1));

    % 4 -> 1: Constant-volume heat rejection
    Q_out = m * cv * (T4 - T1);
    W_net = Q_in - Q_out;

    % Closed high-pressure loop (1 -> 2 -> 3 -> 4 -> 1)
    ideal.V = [V1, V2, V3, V4, V1];
    ideal.P = [p1, P2, P3, P4, p1];

    % Gas-exchange strokes at p1 (BDC -> TDC exhaust, TDC -> BDC intake)
    ideal.V_gas = [V1, V2, V1];
    ideal.P_gas = [p1, p1, p1];

    ideal.states.P = [p1, P2, P3, P4];
    ideal.states.V = [V1, V2, V3, V4];
    ideal.states.T = [T1, T2, T3, T4];

    ideal.W_net        = W_net;
    ideal.IMEP_bar     = (W_net / Vd) / 1e5;
    ideal.Pmax_bar     = max(ideal.P) / 1e5;
    ideal.cutoff_ratio = V3 / V2;
    ideal.eta          = W_net / Q_in;
end