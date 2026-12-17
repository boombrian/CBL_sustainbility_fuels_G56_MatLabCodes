function u_isX = emissions_error(X_gas, mdot_air, mdot_f, Pi_mean, M_gas, M_exh, toGkWh, u_X_gas, u_Pi)
%EMISSIONS_ERROR 1-sigma systematic uncertainty of specific emission [g/kWhr].
    if ~isfinite(X_gas) || ~isfinite(Pi_mean) || Pi_mean == 0
        u_isX = NaN;
        return;
    end

    mdot_exh = mdot_air + mdot_f;
    isX_mean = (X_gas * (M_gas / M_exh) * mdot_exh) / Pi_mean * toGkWh;

    s_X  = ((M_gas / M_exh) * (mdot_exh / Pi_mean)) * toGkWh;
    s_Pi = -isX_mean / Pi_mean;

    u_isX = sqrt((s_X * u_X_gas)^2 + (s_Pi * u_Pi)^2);
end