%% Per-cycle plots: F1 p-CA all cycles, F2 pV (IMEP 1.5 bar sweep, SOI 12-21), F4 per-cycle KPI boxes (all loads)
clear; close all;
here = fileparts(mfilename('fullpath'));
addpath(here, fullfile(here,'..','..','..','..','MATLAB'));    % helpers + cylinder_volume.m
figDir = fullfile(here,'..','figures'); if ~exist(figDir,'dir'), mkdir(figDir); end
D = load_loads_OME12_5(here);
S = style_OME12_5(10);
R = D(1).R; soi = D(1).soi; n = numel(R);
cmap = interp1([0 1],[S.blue2;S.red],linspace(0,1,n));
ttl = @(r) sprintf('SOI %d° bTDC', soi(r));

% F1. p-CA, all cycles
f = figure('Color','w','Position',[30 30 1500 680]); nCol = ceil(n/2); tl = tiledlayout(f,2,nCol,'TileSpacing','compact','Padding','compact');
title(tl, ['OME12.5, ' D(1).label ': all 200 cycles'],'FontWeight','bold');
for r=1:n
    ax=nexttile(tl); hold(ax,'on'); plot(ax,R(r).ca,R(r).p,'Color',S.grey,'LineWidth',0.4);
    plot(ax,R(r).ca,mean(R(r).p,2),'Color',S.blue,'LineWidth',2); plot(ax,R(r).ca,R(r).p(:,10),'Color',S.red,'LineWidth',1.2);
    xlim(ax,[-30 50]); ylim(ax,[0 75]); title(ax,ttl(r)); if r>n-nCol, xlabel(ax,'Crank angle [°aTDC]'); end; if mod(r-1,nCol)==0, ylabel(ax,'p [bar]'); end
end
h = findobj(ax,'Type','line'); legend(ax,[h(end) h(2) h(1)],{'all cycles','mean','cycle 10'},'Location','northeast');
save_fig_OME12_5(f,figDir,'F1_pCA_all_cycles');

% F2. pV linear + log-log (mean cycle)
f = figure('Color','w','Position',[30 30 1200 480]); tl = tiledlayout(f,1,2,'TileSpacing','compact','Padding','compact');
title(tl, ['OME12.5, ' D(1).label ': pV diagram'],'FontWeight','bold');
ax1=nexttile(tl); hold on; ax2=nexttile(tl); hold on;
for r=1:n
    pm=mean(R(r).p,2); plot(ax1,R(r).V*1e3,pm,'Color',cmap(r,:),'LineWidth',1.5); plot(ax2,R(r).V*1e3,pm,'Color',cmap(r,:),'LineWidth',1.5);
end
set(ax2,'XScale','log','YScale','log'); xlim(ax2,[0.03 0.8]); set(ax2,'XTick',[0.03 0.05 0.1 0.2 0.5 0.8],'YTick',[1 2 5 10 20 50]);
xlabel(ax1,'V [L]'); ylabel(ax1,'p [bar]'); title(ax1,'linear'); xlabel(ax2,'V [L]'); ylabel(ax2,'p [bar]'); title(ax2,'log-log');
legend(ax1,compose('SOI %d°',soi),'Location','northeast','Box','off');
save_fig_OME12_5(f,figDir,'F2_pV');

% F4. KPIs per cycle: box per SOI, colour per load
K = {'eta','\eta_i [%] (LHV 44 MJ/kg assumed)'; 'isfc','isfc [g/kWh]'; 'isCO2','isCO_2 [g/kWh]'; 'isNOx','isNO_x [g/kWh]'};
f = figure('Color','w','Position',[30 30 1300 820]); tl = tiledlayout(f,2,2,'TileSpacing','compact','Padding','compact');
title(tl, 'OME12.5: KPIs per cycle (box = 200 cycles)','FontWeight','bold');
for k=1:4
    ax=nexttile(tl); x=[]; y=[]; gL=[];
    for L=1:3
        for r=1:numel(D(L).R)
            v=D(L).R(r).(K{k,1}); if all(isnan(v)), continue; end
            x=[x D(L).soi(r)*ones(1,numel(v))]; y=[y v]; gL=[gL L*ones(1,numel(v))]; %#ok<AGROW>
        end
    end
    gC = categorical(gL, 1:3, {D.label});
    boxchart(ax, x, y, 'GroupByColor', gC, 'MarkerStyle','.');
    colororder(ax, S.load);
    xlim(ax,[11.4 21.6]); xticks(ax,12:21); ylabel(ax,K{k,2}); xlabel(ax,'SOI [°bTDC]');
    if k==1, legend(ax,'Location','best','FontSize',9); end
end
save_fig_OME12_5(f,figDir,'F4_KPIs_per_cycle');
