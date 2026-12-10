function eng = engine_constants()
%ENGINE_CONSTANTS Returns Hatz 1D90E geometry, constants, and analysis settings.

    arguments (Output)
        eng (1,1) struct
    end

    % Units (associated conversions w.r.t. SI unit)
    eng.mm      = 1e-3;
    eng.bar     = 1e5;             % [Pa/bar]
    eng.g       = 1e-3;            % [kg/g]
    eng.cm3     = 1e-6;            % [m^3/cm^3]
    eng.kWhr    = 1000 * 3600;     % [J/kWhr]
    eng.toGkWh  = (1 / eng.g) * eng.kWhr;
    eng.volperc = 0.01;
    eng.ppm     = 1e-6;

    % Hatz 1D90E cylinder geometry - taken from the project handbook. 
    eng.Cyl.Bore             = 104 * eng.mm;
    eng.Cyl.Stroke           = 85 * eng.mm;
    eng.Cyl.ConRod           = 136.5 * eng.mm;
    eng.Cyl.CompressionRatio = 21.5;
    eng.Cyl.TDCangle         = 0;

    eng.Vd = pi/4 * eng.Cyl.Bore^2 * eng.Cyl.Stroke; % [m^3]
    eng.Vc = eng.Vd / (eng.Cyl.CompressionRatio - 1); % [m^3]

    % Operating & crank-angle grid settings
    eng.N            = 1500;       % [rpm]
    eng.n_R          = 2;          % [-] 4-stroke revolutions per cycle
    eng.CaResolution = 0.2;        % [deg CA]
    eng.NptsPerCycle = round(720 / eng.CaResolution);
    eng.CaGrid       = (-360:eng.CaResolution:(360 - eng.CaResolution)).';
    eng.VGrid        = cylinder_volume(eng.CaGrid, eng.Cyl); % [m^3]

    % Thermodynamic & signal-processing constants
    eng.gamma     = 1.35; % [-] constant specific heat ratio (ideal & aROHR)
    eng.cp        = 1005; % [J/(kg*K)]
    eng.R         = 287;  % [J/(kg*K)]
    eng.polyOrder = 2;    % Savitzky-Golay polynomial order
    eng.frameLen  = 15;   % Savitzky-Golay frame length (odd)

    % Molar masses [kg/mol] & CO2 equivalency factors [-]
    eng.M_NO2 = 46.0055e-3;
    eng.M_CO2 = 44.0095e-3;
    eng.M_CO  = 28.0100e-3;
    eng.M_HC  = 13.8500e-3;
    eng.M_exh = 28.8e-3;

    eng.GWP_CO2 = 1;
    eng.GWP_HC  = 3.4;
    eng.GWP_CO  = 0;
end