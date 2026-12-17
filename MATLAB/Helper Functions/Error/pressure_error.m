function u_p_bar = pressure_error(pressure_bar, uSpec)
%PRESSURE_ERROR 1-sigma sensor, supply, and DAQ pressure uncertainty [bar].
    arguments (Input)
        pressure_bar double
        uSpec        struct = uncertainty_specs()
    end

    slope_pctVs_per_bar = 0.350;
    slope_V_per_bar     = 0.00350 * uSpec.Vs_nom;

    % Sensata CPOS linear error bound across 0..220 bar
    p_pos   = max(pressure_bar, 0);
    B_pctVs = uSpec.B0_pctVs + ((uSpec.Bmax_pctVs - uSpec.B0_pctVs) / 220) .* p_pos;
    u_cpos  = (B_pctVs ./ slope_pctVs_per_bar) ./ sqrt(3);

    % Supply voltage tolerance (+/-Vs_rel_tol)
    u_Vs_V = (uSpec.Vs_rel_tol * uSpec.Vs_nom) / sqrt(3);
    u_Vs   = ((0.115 + 0.00350 .* p_pos) .* u_Vs_V) ./ slope_V_per_bar;

    % DAQ 1-sigma noise/quantization
    u_daq = uSpec.daq_1sig_V / slope_V_per_bar;

    u_p_bar = sqrt(u_cpos.^2 + u_Vs.^2 + u_daq^2);
end