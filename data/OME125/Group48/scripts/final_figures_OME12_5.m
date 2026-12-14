%% Report figure set, OME12.5 SOI sweep (2026-12-04), three loads (aimed IMEP 1.5 / 3 / 4.5 bar)
% Error bars = ±1 std over the 200 cycles of each test point. All emissions in g/kWh
% (soot from FSN with the AVL 415S correlation, see kpi_cycle_data_OME12_5.m).
clear; close all;
here = fileparts(mfilename('fullpath'));
addpath(here, fullfile(here,'..','..','..','..','MATLAB'));    % helpers + cylinder_volume.m
out = fullfile(here,'..','figures'); if ~exist(out,'dir'), mkdir(out); end
D = load_loads_OME12_5(here);
S = style_OME12_5(12);
xl = 'CA50 [°aTDC]';
ca50 = @(L) [D(L).R.CA50m]';                     % CA50 of the mean cycle (as in the results CSV)
allCA = [ca50(1); ca50(2); ca50(3)]; xr = [floor(min(allCA))-0.5, ceil(max(allCA))+0.5];

%% Fig 1: mean pressure (row 1) and aROHR (row 2), one column per load
f = figure('Color','w','Position',[50 50 1500 760]); tl = tiledlayout(f,2,3,'TileSpacing','compact','Padding','compact');
title(tl,'OME12.5: combustion traces','FontWeight','bold');
for row = 1:2
    for L = 1:3
        R = D(L).R; n = numel(R); cmap = interp1([0 1],[S.blue2;S.red],linspace(0,1,max(n,2))); cmap = cmap(1:n,:);
        ax = nexttile(tl); hold(ax,'on');
        for r = 1:n
            if row == 1, plot(ax, R(r).ca, R(r).pm, 'Color', cmap(r,:));
            else,        plot(ax, R(r).ca, R(r).aROHR, 'Color', cmap(r,:)); end
        end
        if row == 1
            xlim(ax,[-30 50]); ylim(ax,[0 80]); title(ax, D(L).label); if L == 1, ylabel(ax,'p_{cyl} [bar]'); end
            legend(ax, compose('SOI %d°', D(L).soi), 'Location','northeast','FontSize',9);
        else
            xlim(ax,[-20 40]); yline(ax,0,'Color',S.grey,'LineWidth',1); xlabel(ax,'Crank angle [°aTDC]');
            if L == 1, ylabel(ax,'aROHR [J/°]'); end
        end
    end
end
save_fig_OME12_5(f,out,'1_combustion_traces');

%% Fig 2: CA50 vs SOI with linear fit per load
f = figure('Color','w','Position',[50 50 640 480]); ax = axes(f); hold(ax,'on'); h = gobjects(3,1);
ytx = [0.16 0.09 0.02];
for L = 1:3
    [~, e] = ms_OME12_5(D(L).R, 'CA50'); x = D(L).soi; y = ca50(L);
    h(L) = errorbar(ax, x, y, e, S.mk{L}, 'Color', S.load(L,:), 'MarkerFaceColor', S.load(L,:), 'MarkerSize', 7, 'CapSize', 4, 'LineWidth', 1.4);
    c = polyfit(x, y, 1); xf = [min(x) max(x)];
    plot(ax, xf, polyval(c,xf), '--', 'Color', S.load(L,:), 'LineWidth', 1.4);
    text(ax,'Units','normalized','Position',[0.03 ytx(L)],'String',sprintf('CA50 = %.2f·SOI + %.2f',c),'Color',S.load(L,:),'FontSize',11);
end
xlim(ax,[11.5 21.5]); xticks(ax,12:21); xlabel(ax,'SOI [°bTDC]'); ylabel(ax,'CA50 [°aTDC]'); title(ax,'OME12.5: CA50 vs SOI');
legend(ax, h, {D.label}, 'Location','northeast','FontSize',10);
save_fig_OME12_5(f,out,'2_CA50_vs_SOI');

%% Fig 2b: (a) ignition delay and (b) burn duration vs SOI, all three loads in each subplot
f = figure('Color','w','Position',[50 50 1100 430]); tl = tiledlayout(f,1,2,'TileSpacing','compact','Padding','compact');
title(tl,'OME12.5: ignition delay and burn duration','FontWeight','bold');
vv = {'IgnDelay','Ignition delay, CA10 − SOI_{det} [°CA]','(a) Ignition delay'; ...
      'BurnDur', 'Burn duration, CA90 − CA10 [°CA]',     '(b) Burn duration'};
for k = 1:2
    ax = nexttile(tl); hold(ax,'on'); h = gobjects(3,1);
    for L = 1:3, [m,e] = ms_OME12_5(D(L).R, vv{k,1}); h(L) = eb_OME12_5(ax, D(L).soi, m, e, S.load(L,:), S.mk{L}); end
    xlim(ax,[11.5 21.5]); xticks(ax,12:21); xlabel(ax,'SOI [°bTDC]'); ylabel(ax,vv{k,2}); title(ax,vv{k,3});
    if k == 1, legend(ax, h, {D.label}, 'Location','best','FontSize',10); end
end
save_fig_OME12_5(f,out,'2b_ignition_delay_burn_duration');

%% Fig 3: NOx and soot vs CA50 (g/kWh)
f = figure('Color','w','Position',[50 50 1100 430]); tl = tiledlayout(f,1,2,'TileSpacing','compact','Padding','compact');
title(tl,'OME12.5: NO_x and soot vs combustion phasing','FontWeight','bold');
vv = {'isNOx','isNO_x [g/kWh]','(a) NO_x'; 'isSoot','isSoot [g/kWh]','(b) Soot'};
for k = 1:2
    ax = nexttile(tl); hold(ax,'on'); h = gobjects(3,1);
    for L = 1:3, [m,e] = ms_OME12_5(D(L).R, vv{k,1}); h(L) = eb_OME12_5(ax, ca50(L), m, e, S.load(L,:), S.mk{L}); end
    xlim(ax,xr); xlabel(ax,xl); ylabel(ax,vv{k,2}); title(ax,vv{k,3});
end
legend(ax, h, {D.label}, 'Location','best','FontSize',10);
save_fig_OME12_5(f,out,'3_NOx_soot_vs_CA50');

%% Fig 4: NOx-soot trade-off (g/kWh)
f = figure('Color','w','Position',[50 50 640 480]); ax = axes(f); hold(ax,'on'); h = gobjects(3,1);
for L = 1:3
    [x,ex] = ms_OME12_5(D(L).R,'isNOx'); [y,ey] = ms_OME12_5(D(L).R,'isSoot'); s = D(L).soi;
    h(L) = errorbar(ax, x, y, ey, ey, ex, ex, ['-' S.mk{L}], 'Color', S.load(L,:), 'MarkerFaceColor', S.load(L,:), 'MarkerSize', 6, 'CapSize', 3);
    for i = 1:numel(s), text(ax, x(i), y(i), sprintf('  %d°', s(i)), 'FontSize', 9, 'Color', [.3 .3 .3], 'VerticalAlignment','bottom'); end
end
xlabel(ax,'isNO_x [g/kWh]'); ylabel(ax,'isSoot [g/kWh]'); title(ax,{'OME12.5: NO_x–soot trade-off','(labels = SOI °bTDC)'});
legend(ax, h, {D.label}, 'Location','best','FontSize',10);
save_fig_OME12_5(f,out,'4_NOx_soot_tradeoff');

%% Fig 5: specific emissions vs CA50
f = figure('Color','w','Position',[50 50 1100 430]); tl = tiledlayout(f,1,2,'TileSpacing','compact','Padding','compact');
title(tl,'OME12.5: indicated specific emissions','FontWeight','bold');
vv = {'isNOx','isNO_x [g/kWh]','(a) isNO_x'; 'isCO2','isCO_2 [g/kWh]','(b) isCO_2'};
for k = 1:2
    ax = nexttile(tl); hold(ax,'on'); h = gobjects(3,1);
    for L = 1:3, [m,e] = ms_OME12_5(D(L).R, vv{k,1}); h(L) = eb_OME12_5(ax, ca50(L), m, e, S.load(L,:), S.mk{L}); end
    xlim(ax,xr); xlabel(ax,xl); ylabel(ax,vv{k,2}); title(ax,vv{k,3});
end
legend(ax, h, {D.label}, 'Location','best','FontSize',10);
save_fig_OME12_5(f,out,'5_specific_emissions_vs_CA50');

%% Fig 6: efficiency & stability vs CA50
f = figure('Color','w','Position',[50 50 1400 430]); tl = tiledlayout(f,1,3,'TileSpacing','compact','Padding','compact');
title(tl,'OME12.5: efficiency and stability','FontWeight','bold');
vv = {'eta','\eta_i [%]','(a) \eta_i (LHV 44 MJ/kg assumed)'; 'isfc','isfc [g/kWh]','(b) isfc'; 'COV','COV_{IMEP} [%]','(c) Cycle-to-cycle variation'};
for k = 1:3
    ax = nexttile(tl); hold(ax,'on'); h = gobjects(3,1);
    for L = 1:3
        if k < 3, [m,e] = ms_OME12_5(D(L).R, vv{k,1});
        else, [mi,si] = ms_OME12_5(D(L).R,'IMEP'); m = 100*si./mi; e = []; end
        h(L) = eb_OME12_5(ax, ca50(L), m, e, S.load(L,:), S.mk{L});
    end
    if k == 3, yline(ax,5,'--','5 %','Color',S.grey,'LineWidth',1.3); end
    xlim(ax,xr); xlabel(ax,xl); ylabel(ax,vv{k,2}); title(ax,vv{k,3});
end
legend(ax, h, {D.label}, 'Location','best','FontSize',10);
save_fig_OME12_5(f,out,'6_efficiency_stability_vs_CA50');
