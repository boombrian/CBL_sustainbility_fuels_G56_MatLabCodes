function uSpec = uncertainty_specs()
%UNCERTAINTY_SPECS Central 1-sigma uncertainty inputs across all analyses.
    uSpec = struct();

    % Pressure sensor (Sensata CPOS), supply & DAQ
    uSpec.Vs_nom      = 5.0;          % Nominal supply voltage [V]
    uSpec.Vs_rel_tol  = 0.05;         % Supply tolerance (+/-5%)
    uSpec.B0_pctVs    = 1.0;          % CPOS bound at 0 bar [% Vs]
    uSpec.Bmax_pctVs  = 2.0;          % CPOS bound at 220 bar [% Vs]
    uSpec.daq_1sig_V  = 692e-6 / 3;   % DAQ 1-sigma equivalent [V]

    % Pegging & crank-angle alignment (1-sigma)
    uSpec.u_pint_bar   = 0.02;        % Intake pressure 1-sigma [bar]
    uSpec.u_theta_1sig = 0.1 / sqrt(3); % Encoder +/-0.1 deg tilt bound -> 1-sigma [deg CA]

    % Analyzer & smoke display resolution (1-sigma = dx / (2*sqrt(3)))
    uSpec.u_res_ppm     = 1 / (2 * sqrt(3));    % NOx: 1 ppm step [ppm]
    uSpec.u_res_hc_ppm  = 10 / (2 * sqrt(3));   % HC: 10 ppm step (x10 display) [ppm]
    uSpec.u_res_volperc = 0.01 / (2 * sqrt(3)); % CO, CO2: 0.01 vol% step [vol%]
    uSpec.u_res_FSN     = 0.01 / (2 * sqrt(3)); % FSN: 0.01 FSN step [-]
end