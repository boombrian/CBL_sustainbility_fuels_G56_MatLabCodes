%% Post-processing OME12.5 SOI sweep (1.35 bar with datasets, 3.5 bar photo-only)
% Input : OME12.5_recorded_plus_calculated.csv + fdaq/sdaq in '../raw_data'
% Output: figures/*.pdf (vector) and *.png (preview)
clear; clc; close all;
here = fileparts(mfilename('fullpath'));
addpath(here, fullfile(here,'..','..','..','..','MATLAB'));   % cylinder_volume.m (repo MATLAB folder)
dataDir = fullfile(here, '..', 'raw_data');
figDir = fullfile(here, '..', 'figures'); if ~exist(figDir,'dir'), mkdir(figDir); end

T = readtable(fullfile(here,'..','data','others','OME12.5_recorded_plus_calculated.csv'), 'VariableNamingRule','preserve');
lo = T.IMEP_target_bar == 1.35;  hi = T.IMEP_target_bar == 3.5;
% 1.35 bar SOI14 gas photo is a purge/zero reading -> exclude
purge = lo & T.SOI_deg_BTDC == 14;
for v = {'gas_CO_vol','gas_CO2_vol','gas_HC_display_x10ppm','gas_O2_vol','gas_NOx_ppm','gas_lambda'}
    T.(v{1})(purge) = NaN;
end

%% Style (scientific-figure-making palette)
C.blue = [15 77 146]/255;  C.blue2 = [55 117 186]/255; C.red = [182 67 66]/255;
C.teal = [66 148 158]/255; C.violet = [154 77 142]/255; C.grey = [207 206 206]/255;
set(groot,'defaultAxesFontName','Arial','defaultAxesFontSize',13,'defaultAxesLineWidth',1.5, ...
    'defaultAxesTickDir','out','defaultAxesBox','off','defaultLineLineWidth',2, ...
    'defaultLegendBox','off','defaultTextFontName','Arial');
mk = {'o','MarkerSize',7,'LineWidth',2};

%% Engine geometry (KPI_analysis.m)
B=0.104; S=0.085; L=0.1365; rc=21.5; a=S/2; gam=1.35;
Vd=pi/4*B^2*S; Vc=Vd/(rc-1);

%% Mean pressure trace and aROHR per SOI (1.35 bar)
soiL = T.SOI_deg_BTDC(lo); n = numel(soiL);
cmap = interp1([0 1], [C.blue2; C.red], linspace(0,1,n));
P = cell(n,1); Q = cell(n,1);
for k = 1:n
    f = fullfile(dataDir, T.dataset_fdaq{find(lo,1)+k-1});
    d = readmatrix(f);  nc = size(d,1)/3600;  ca = d(1:3600,1);
    p = reshape(d(:,2), 3600, nc);
    [~,iB] = min(abs(ca+180));
    p = p + (T.sdaq_p_int_bar(find(lo,1)+k-1) - mean(p(iB,:)));
    pm = smoothdata(mean(p,2), 'sgolay', 15) * 1e5;
    th = deg2rad(ca);
    V = Vc + pi/4*B^2*(L + a - a*cos(th) - sqrt(L^2 - (a*sin(th)).^2));
    dth = 0.2;
    Q{k} = (gam/(gam-1)*pm.*gradient(V)/dth + 1/(gam-1)*V.*gradient(pm)/dth);   % J/deg
    P{k} = pm/1e5;
end

%% Fig 1: pressure + aROHR
f1 = figure('Color','w','Position',[100 100 1000 420]);
tiledlayout(1,2,'TileSpacing','compact','Padding','compact');
nexttile; hold on;
for k=1:n, plot(ca, P{k}, 'Color', cmap(k,:)); end
xlim([-30 50]); xlabel('Crank angle [°aTDC]'); ylabel('p_{cyl} [bar]'); title('Mean cylinder pressure');
nexttile; hold on;
for k=1:n, plot(ca, Q{k}, 'Color', cmap(k,:)); end
xlim([-30 50]); yline(0,'Color',C.grey,'LineWidth',1);
xlabel('Crank angle [°aTDC]'); ylabel('aROHR [J/°]'); title('Apparent rate of heat release');
legend(compose('SOI %d° bTDC', soiL), 'Location','northeast','FontSize',10);
sgtitle('OME12.5, IMEP 1.35 bar, 1500 rpm','FontSize',14,'FontWeight','bold');
save_fig(f1, figDir, 'fig1_pressure_aROHR');

%% Fig 2: combustion phasing vs SOI
% CA50 as computed by LabVIEW (read from screen photos); linear fit per load
f2 = figure('Color','w','Position',[100 100 600 440]); hold on;
grp = {lo, C.blue, 'o', 'IMEP 1.35 bar'; hi, C.red, 's', 'IMEP 3.5 bar'};
h = gobjects(2,1); ytxt = [1.2 8.6];
for k = 1:2
    xs = T.SOI_deg_BTDC(grp{k,1}); ys = T.screen_CA50_deg_ATDC(grp{k,1});
    ok = ys > -5;                  % 1.35 bar SOI17 screen value -6.1 is a display glitch
    h(k) = scatter(xs(ok), ys(ok), 60, grp{k,2}, 'filled', grp{k,3});
    c = polyfit(xs(ok), ys(ok), 1); xf = [min(xs) max(xs)];
    plot(xf, polyval(c,xf), '--', 'Color', grp{k,2}, 'LineWidth', 1.5);
    text(min(xs)+0.4, ytxt(k), sprintf('CA50 = %.2f·SOI + %.2f', c(1), c(2)), 'Color', grp{k,2}, 'FontSize', 12);
end
xlabel('SOI [°bTDC]'); ylabel('CA50 [°aTDC]');
legend(h, grp(:,4), 'Location','northeast');
title('Combustion phasing');
save_fig(f2, figDir, 'fig2_CA50_vs_SOI');

%% Fig 3: performance vs CA50 (1.35 bar)
x = T.calc_CA50_deg_ATDC(lo);
f3 = figure('Color','w','Position',[100 100 1000 380]);
tiledlayout(1,3,'TileSpacing','compact','Padding','compact');
nexttile; plot(x, T.calc_Pmax_meancycle_bar(lo), '-o','Color',C.blue,'MarkerFaceColor',C.blue);
xlabel('CA50 [°aTDC]'); ylabel('p_{max} [bar]'); title('Peak pressure');
% IMEP was held by hand (knob), so plot isfc instead: needs no LHV
Pi_kW = T.calc_IMEP_bar(lo)*1e5*Vd*1500/(60*2)/1e3;
isfc = T.sdaq_mdot_fuel_gps(lo)*3600 ./ Pi_kW;              % g/kWh
nexttile; plot(x, isfc, '-o','Color',C.blue,'MarkerFaceColor',C.blue);
xlabel('CA50 [°aTDC]'); ylabel('isfc [g/kWh]'); title('Indicated specific fuel cons.');
nexttile; plot(x, T.calc_COV_IMEP_pct(lo), '-o','Color',C.red,'MarkerFaceColor',C.red);
xlabel('CA50 [°aTDC]'); ylabel('COV_{IMEP} [%]'); title('Cycle-to-cycle variation');
save_fig(f3, figDir, 'fig3_performance_vs_CA50');

%% Fig 4: emissions vs SOI, both loads
f4 = figure('Color','w','Position',[100 100 1000 380]);
tiledlayout(1,3,'TileSpacing','compact','Padding','compact');
flag = lo & T.SOI_deg_BTDC == 16;   % gas maybe not stabilised
vars = {'gas_NOx_ppm','NO_x [ppm]','NO_x'; 'smoke_FSN_mean','FSN [-]','Smoke'; 'gas_lambda','\lambda [-]','Air excess ratio'};
for v = 1:3
    nexttile; hold on;
    plot(T.SOI_deg_BTDC(lo), T.(vars{v,1})(lo), '-o','Color',C.blue,'MarkerFaceColor',C.blue);
    plot(T.SOI_deg_BTDC(hi), T.(vars{v,1})(hi), '-s','Color',C.red,'MarkerFaceColor',C.red);
    if v ~= 2, plot(T.SOI_deg_BTDC(flag), T.(vars{v,1})(flag), 'o','Color',C.violet,'MarkerSize',13,'LineWidth',1.5); end
    xlabel('SOI [°bTDC]'); ylabel(vars{v,2}); title(vars{v,3});
end
legend({'IMEP 1.35 bar','IMEP 3.5 bar','possibly unstable'},'Location','best','FontSize',10);
save_fig(f4, figDir, 'fig4_emissions_vs_SOI');

%% Fig 5: NOx-soot trade-off
f5 = figure('Color','w','Position',[100 100 560 420]); hold on;
plot(T.gas_NOx_ppm(lo), T.smoke_FSN_mean(lo), '-o','Color',C.blue,'MarkerFaceColor',C.blue);
plot(T.gas_NOx_ppm(hi), T.smoke_FSN_mean(hi), '-s','Color',C.red,'MarkerFaceColor',C.red);
i1 = find(lo & ~isnan(T.gas_NOx_ppm));
for i = [i1(1); i1(end); find(hi & ~isnan(T.gas_NOx_ppm))]'
    text(T.gas_NOx_ppm(i)+5, T.smoke_FSN_mean(i)+0.002, sprintf('%d°', T.SOI_deg_BTDC(i)), 'FontSize',10);
end
xlabel('NO_x [ppm]'); ylabel('FSN [-]'); title('NO_x–soot trade-off');
legend({'IMEP 1.35 bar','IMEP 3.5 bar'},'Location','northeast');
save_fig(f5, figDir, 'fig5_NOx_FSN_tradeoff');

function save_fig(fh, d, name)
    exportgraphics(fh, fullfile(d,[name '.pdf']), 'ContentType','vector');
    exportgraphics(fh, fullfile(d,[name '.png']), 'Resolution',300);
end
