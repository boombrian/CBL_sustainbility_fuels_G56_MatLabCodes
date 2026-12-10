%% KPI overview: one panel per KPI vs SOI (from injection_sweep_OME12p5.m results)
% Error bars = ±1 std over the 200 cycles of each test point, only for KPIs with a per-cycle value
% (per-cycle values from kpi_cycle_data_OME12p5.m, same calculation as kpi_cycles_OME12p5.m).
clear; close all;
showSpecificStd = true;   % isfc/isNOx/isCO2e/isHC error bars: numerator is time-averaged, so their spread is only the IMEP spread
here = fileparts(mfilename('fullpath'));
addpath(here, fullfile(here,'..','..','..','..','MATLAB'));   % cylinder_volume.m (repo MATLAB folder)
S = readtable(fullfile(here,'..','data','others','injection_sweep_OME12.5_results.csv'));
T = readtable(fullfile(here,'..','data','others','OME12.5_recorded_plus_calculated.csv'),'VariableNamingRule','preserve');
S.CA50_LV = T.screen_CA50_deg_ATDC(T.IMEP_target_bar==1.35); S.CA50_LV(S.CA50_LV < -5) = NaN;   % SOI 17: display glitch
[R, soi] = kpi_cycle_data_OME12p5(fullfile(here,'..','raw_data'), fullfile(here,'..','data','emissions_OME12.5_IMEP1.35.csv'));
assert(isequal(soi(:), S.SOI(:)), 'SOI order of raw files and results CSV differs');
C = [15 77 146; 55 117 186; 182 67 66; 66 148 158; 154 77 142]/255;
set(groot,'defaultAxesFontName','Arial','defaultAxesFontSize',11,'defaultAxesLineWidth',1.3, ...
    'defaultAxesTickDir','out','defaultAxesBox','off','defaultLineLineWidth',1.8);
% field | y-label | colour | per-cycle field for error bar ('' = none)
K = {'IMEP','IMEP [bar]',1,'IMEP'; 'COV','COV_{IMEP} [%]',5,''; 'Pmax','p_{max} [bar]',1,'Pmax'; 'CA50_LV','CA50 [°aTDC]',2,'';
     'IgnDelay','Ignition delay [°CA]',4,''; 'isfc','isfc [g/kWh]',2,'isfc'; 'isNOx','isNO_x [g/kWh]',3,'isNOx';
     'isCO2e','isCO_2e [g/kWh]',4,'isCO2e'; 'isHC','isHC [g/kWh]',3,'isHC'; 'FSN','FSN [-]',1,''; 'Lambda','\lambda [-]',2,''};
if ~showSpecificStd, K(ismember(K(:,1),{'isfc','isNOx','isCO2e','isHC'}),4) = {''}; end

f = figure('Color','w','Position',[40 40 1400 900]);
tl = tiledlayout(f,3,4,'TileSpacing','compact','Padding','compact');
title(tl,'OME12.5, IMEP 1.35 bar, 1500 rpm: KPIs per test point','FontWeight','bold');
for k = 1:size(K,1)
    ax = nexttile(tl); c = C(K{k,3},:);
    y = S.(K{k,1}); ok = ~isnan(y);          % plot only existing points -> line bridges the gaps
    if isempty(K{k,4})
        plot(ax, S.SOI(ok), y(ok), '-o', 'Color', c, 'MarkerFaceColor', c, 'MarkerSize', 5, 'LineWidth', 1.8);
    else
        m  = arrayfun(@(r) mean(R(r).(K{k,4})), 1:numel(R))';
        sd = arrayfun(@(r) std(R(r).(K{k,4})),  1:numel(R))';
        dev = 100*abs(m - y)./abs(y);        % check: mean of per-cycle values vs CSV
        fprintf('%-7s max |mean(cycles) - CSV| = %.3f %%\n', K{k,1}, max(dev(ok)));
        if any(dev(ok) > 1), warning('%s: mean of per-cycle values differs >1%% from CSV', K{k,1}); end
        errorbar(ax, S.SOI(ok), y(ok), sd(ok), '-o', 'Color', c, 'MarkerFaceColor', c, 'MarkerSize', 5, ...
                 'LineWidth', 1.8, 'CapSize', 4);
    end
    xlim(ax,[13.5 21.5]); xticks(ax,14:21); ylabel(ax, K{k,2});
    if k >= 8, xlabel(ax,'SOI [°bTDC]'); end
end
exportgraphics(f, fullfile(here,'..','figures','E_KPI_overview.pdf'),'ContentType','vector');
exportgraphics(f, fullfile(here,'..','figures','E_KPI_overview.png'),'Resolution',300);
