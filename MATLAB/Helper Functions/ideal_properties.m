function props = ideal_properties(fuelName)

    arguments (Input)
        fuelName string
    end
    
    arguments (Output)
        props struct
    end

    fuelKey = upper(strtrim(string(fuelName)));

    % Common units (consistent with injection_sweep.m)
    MJ = 1e6;
    g  = 1e-3;
    dm = 0.1;

    switch fuelKey
        case "OME125"
            props.fuelName = "OME125";
            props.LHV      = 39.29 * MJ;        % [J/kg]
            props.AF_stoic = 13.37;             % [-], update if known
            props.rho_liq  = 861.38 * g / dm^3; % [kg/m^3], update if known
        case "OME25"
            props.fuelName = "OME25";
            props.LHV      = 36.08 * MJ;        % [J/kg]
            props.AF_stoic = 12.16;             % [-], update if known
            props.rho_liq  = 886.75 * g / dm^3; % [kg/m^3], update if known
        case "HVO"
            props.fuelName = "HVO";
            props.LHV      = 44.0 * MJ;         % [J/kg]
            props.AF_stoic = 15.08;              % [-] typical paraffinic diesel/HVO
            props.rho_liq  = 780 * g / dm^3;    % [kg/m^3]
        case "B7DIESEL"
            props.fuelName = "B7Diesel";
            props.LHV      = 42.7 * MJ;         % [J/kg]
            props.AF_stoic = 14.65;             % [-]
            props.rho_liq  = 836 * g / dm^3;    % [kg/m^3]
        case "PUREDIESEL"
            props.fuelName = "PureDiesel";
            props.LHV      = 43.1 * MJ;         % [J/kg]
            props.AF_stoic = 14.82;             % [-]
            props.rho_liq  = 832 * g / dm^3;    % [kg/m^3]
        otherwise
            error('ideal_properties:UnknownFuel', 'Unknown fuel "%s".', fuelKey);
    end

    % Cold-air-standard ideal Diesel cycle constants
    props.gamma      = 1.4;    % [-] cp/cv for cold air
    props.cp         = 1005;   % [J/(kg*K)]
    props.R          = 287;    % [J/(kg*K)]
    props.T1_default = 300;    % [K] fallback intake temp if not in sdaq

end