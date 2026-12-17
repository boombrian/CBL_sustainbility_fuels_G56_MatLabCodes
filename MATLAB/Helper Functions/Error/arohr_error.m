function u_arohr = arohr_error(CaVec, pMean_Pa, u_p_loc_Pa, u_peg_Pa, u_theta_deg, slowIn, fuelName, eng)
%AROHR_ERROR 1-sigma uncertainty in aROHR [J/CA] via central finite differences.
    base_arohr = compute_arohr_trace(CaVec, pMean_Pa, slowIn, fuelName, eng);
    sumSq      = zeros(size(base_arohr));

    h_p      = max(1e-3 * eng.bar, 1e-3 * u_p_loc_Pa);
    r_pPlus  = compute_arohr_trace(CaVec, pMean_Pa + h_p, slowIn, fuelName, eng);
    r_pMinus = compute_arohr_trace(CaVec, pMean_Pa - h_p, slowIn, fuelName, eng);
    sens_p   = (r_pPlus - r_pMinus) ./ (2 * h_p);
    sumSq    = sumSq + (sens_p .* u_p_loc_Pa).^2;

    if u_peg_Pa > 0
        h_peg      = max(1e-3 * eng.bar, 0.05 * u_peg_Pa);
        r_pegPlus  = compute_arohr_trace(CaVec, pMean_Pa + h_peg, slowIn, fuelName, eng);
        r_pegMinus = compute_arohr_trace(CaVec, pMean_Pa - h_peg, slowIn, fuelName, eng);
        sens_peg   = (r_pegPlus - r_pegMinus) ./ (2 * h_peg);
        sumSq      = sumSq + (sens_peg .* u_peg_Pa).^2;
    end

    if u_theta_deg > 0
        h_th      = max(1e-4, 0.05 * u_theta_deg);
        r_thPlus  = compute_arohr_trace(CaVec + h_th, pMean_Pa, slowIn, fuelName, eng);
        r_thMinus = compute_arohr_trace(CaVec - h_th, pMean_Pa, slowIn, fuelName, eng);
        sens_th   = (r_thPlus - r_thMinus) ./ (2 * h_th);
        sumSq     = sumSq + (sens_th .* u_theta_deg).^2;
    end

    u_arohr = sqrt(sumSq);
end

function arohr = compute_arohr_trace(ca, p_pa, slowIn, fuelName, eng)
    V        = cylinder_volume(ca, eng.Cyl);
    dpdCa    = gradient(p_pa, eng.CaResolution);
    dVdCa    = gradient(V, eng.CaResolution);
    gamma_CA = gamma_profile(ca, p_pa, V, slowIn, fuelName, eng);
    arohr    = (gamma_CA ./ (gamma_CA - 1)) .* p_pa .* dVdCa + ...
               (1 ./ (gamma_CA - 1)) .* V .* dpdCa;
end