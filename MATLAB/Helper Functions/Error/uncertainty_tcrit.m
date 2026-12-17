function tCrit = uncertainty_tcrit(Ncycles)
%UNCERTAINTY_TCRIT Two-sided ~95% Student's t critical value for Ncycles.
    df = max(Ncycles - 1, 1);
    if exist('tinv', 'file') == 2
        tCrit = tinv(0.975, df);
    else
        tCrit = 1.96 + 2.4 / df;
    end
end