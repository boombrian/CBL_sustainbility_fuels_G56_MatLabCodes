%% injection_sweep_OME92_8.m
% OME92/8 SOI sweep (2026-12-09), three loads (aimed IMEP 1.5 / 3 / 4.5 bar).
% Same processing as injection_sweep_OME12p5.m (see kpi_cycle_data_OME92_8.m).
% Output: data/others/injection_sweep_OME92-8_results.csv (one row per test point, *_std = 1 std over 200 cycles)
%         figures A_traces (MFB + injector current), C_performance, D_emissions
clear; clc; close all;
here = fileparts(mfilename('fullpath'));
addpath(here, fullfile(here,'..','..','..','MATLAB'));    % helpers + cylinder_volume.m
figDir = fullfile(here,'..','figures'); if ~exist(figDir,'dir'), mkdir(figDir); end
D = load_loads_OME92_8(here);
S = style_OME92_8(12);

%% Results table
T = table();
for L = 1:3
    R = D(L).R; n = numel(R);
    t = table(repmat(D(L).aim,n,1), D(L).soi, 'VariableNames', {'IMEP_aim','SOI'});
    for f = {'IMEP','eta','isfc','isNOx','isCO2','isCO2e','isCO','isHC','isSoot','CA50','IgnDelay','BurnDur','Pmax'}
        [m, sd] = ms_OME92_8(R, f{1});
        nm = strrep(f{1}, 'eta', 'eta_i');
        t.(nm) = m; t.([nm '_std']) = sd;
    end
    t.COV = 100*t.IMEP_std./t.IMEP;
    t.P_i = arrayfun(@(r) mean(R(r).W)*1500/120/1e3, 1:n)';
    t.CA10_meancycle = [R.CA10m]'; t.CA50_meancycle = [R.CA50m]'; t.CA90_meancycle = [R.CA90m]';
    t.Pmax_meancycle = [R.Pmax_m]'; t.SOI_det = [R.SOI_det]';
    t.FSN = [R.FSN]'; t.Lambda = [R.Lambda]'; t.mdot_fuel_gps = [R.mdot_fuel]'; t.mdot_air_gps = [R.mdot_air]';
    T = [T; t]; %#ok<AGROW>
    fprintf('\n=== OME92/8, %s (data folder %s) ===\n', D(L).label, D(L).folder);
    disp(t(:, {'SOI','IMEP','COV','CA50','IgnDelay','eta_i','isfc','isNOx','isSoot','Lambda'}));
end
writetable(T, fullfile(here,'..','data','others','injection_sweep_OME92-8_results.csv'));

%% Fig A: MFB and injector current, one column per load
f = figure('Color','w','Position',[50 50 1400 700]);
tl = tiledlayout(f,2,3,'TileSpacing','compact','Padding','compact'); title(tl,'OME92/8: mass fraction burned and injector current','FontWeight','bold');
for row = 1:2
    for L = 1:3
        R = D(L).R; n = numel(R); cmap = interp1([0 1],[S.blue2;S.red],linspace(0,1,max(n,2))); cmap = cmap(1:n,:);
        ax = nexttile(tl); hold(ax,'on');
        for r = 1:n
            if row == 1, plot(ax, R(r).ca, R(r).XB, 'Color', cmap(r,:), 'LineWidth', 1.5);
            else,        plot(ax, R(r).ca, R(r).Imean, 'Color', cmap(r,:), 'LineWidth', 1.5); end
        end
        if row == 1
            xlim(ax,[-10 40]); ylim(ax,[0 1.05]); yline(ax,[0.1 0.5 0.9],':','Color',S.grey,'LineWidth',1);
            title(ax, D(L).label); if L == 1, ylabel(ax,'MFB [-]'); end
            legend(ax, compose('SOI %d°', D(L).soi), 'Location','southeast','FontSize',9);
        else
            xlim(ax,[-30 10]); xlabel(ax,'Crank angle [°aTDC]'); if L == 1, ylabel(ax,'Injector current [A]'); end
        end
    end
end
save_fig_OME92_8(f, figDir, 'A_traces');

%% Fig C: performance vs SOI, Fig D: emissions vs SOI (all loads, mean ± 1σ over 200 cycles)
P = {'C_performance','OME92/8: performance', {'eta_i','\eta_i [%] (LHV 44 MJ/kg assumed)'; 'isfc','isfc [g/kWh]'; 'isNOx','isNO_x [g/kWh]'; 'COV','COV_{IMEP} [%]'};
     'D_emissions','OME92/8: emissions',   {'isCO2e','isCO_2e [g/kWh]'; 'isSoot','isSoot [g/kWh]'; 'isHC','isHC [g/kWh]'; 'Lambda','\lambda [-]'}};
for k = 1:2
    f = figure('Color','w','Position',[50 50 950 700]);
    tl = tiledlayout(f,2,2,'TileSpacing','compact','Padding','compact'); title(tl,P{k,2},'FontWeight','bold');
    V = P{k,3};
    for v = 1:4
        ax = nexttile(tl); hold(ax,'on'); h = gobjects(3,1);
        for L = 1:3
            t = T(T.IMEP_aim == D(L).aim,:); y = t.(V{v,1});
            e = []; if ismember([V{v,1} '_std'], t.Properties.VariableNames), e = t.([V{v,1} '_std']); end
            h(L) = eb_OME92_8(ax, t.SOI, y, e, S.load(L,:), S.mk{L});
        end
        xlim(ax,[13.5 21.5]); xticks(ax,14:21); xlabel(ax,'SOI [°bTDC]'); ylabel(ax,V{v,2});
        if v == 1, legend(ax, h, {D.label}, 'Location','best','FontSize',9); end
    end
    save_fig_OME92_8(f, figDir, P{k,1});
end
