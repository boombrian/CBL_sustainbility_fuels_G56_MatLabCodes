%% KPI_analysis.m plots for every SOI, side by side (OME12.5, IMEP 1.35 bar)
clear; close all;
here = fileparts(mfilename('fullpath'));
addpath(here, fullfile(here,'..','..','..','..','MATLAB'));   % cylinder_volume.m (repo MATLAB folder)
figDir = fullfile(here,'..','figures');
[R, soi] = kpi_cycle_data_OME12p5(fullfile(here,'..','raw_data'), fullfile(here,'..','data','emissions_OME12.5_IMEP1.35.csv'));   % per-cycle KPIs (shared with kpi_overview)
n = numel(soi);
C.blue=[15 77 146]/255; C.blue2=[55 117 186]/255; C.red=[182 67 66]/255; C.grey=[207 206 206]/255;
cmap = interp1([0 1],[C.blue2;C.red],linspace(0,1,n));
set(groot,'defaultAxesFontName','Arial','defaultAxesFontSize',10,'defaultAxesLineWidth',1.2,'defaultAxesTickDir','out','defaultAxesBox','off');
ttl = @(r) sprintf('SOI %d° bTDC', soi(r));
sup = @(t) sprintf('OME12.5, IMEP 1.35 bar, 1500 rpm: %s', t);

% 1. p-CA, all cycles
f = figure('Color','w','Position',[30 30 1500 680]); tl = tiledlayout(f,2,4,'TileSpacing','compact','Padding','compact');
title(tl, sup('pressure vs CA, all 200 cycles'),'FontWeight','bold');
for r=1:n
    ax=nexttile(tl); hold(ax,'on'); plot(ax,R(r).ca,R(r).p,'Color',C.grey,'LineWidth',0.4);
    plot(ax,R(r).ca,mean(R(r).p,2),'Color',C.blue,'LineWidth',2); plot(ax,R(r).ca,R(r).p(:,10),'Color',C.red,'LineWidth',1.2);
    xlim(ax,[-30 50]); ylim(ax,[0 75]); title(ax,ttl(r)); if r>4, xlabel(ax,'Crank angle [°aTDC]'); end; if any(r==[1 5]), ylabel(ax,'p [bar]'); end
end
legend(ax,{'all cycles'},'Location','northeast'); lg = legend(ax); lg.String = {'all cycles'}; 
h = findobj(ax,'Type','line'); legend(ax,[h(end) h(2) h(1)],{'all cycles','mean','cycle 10'},'Location','northeast');
save_fig(f,figDir,'F1_pCA_all_cycles');

% 2. pV linear + log-log (mean cycle, all SOI)
f = figure('Color','w','Position',[30 30 1200 480]); tl = tiledlayout(f,1,2,'TileSpacing','compact','Padding','compact');
title(tl, sup('pV diagram (mean cycle)'),'FontWeight','bold');
ax1=nexttile(tl); hold on; ax2=nexttile(tl); hold on;
for r=1:n
    pm=mean(R(r).p,2); plot(ax1,R(r).V*1e3,pm,'Color',cmap(r,:),'LineWidth',1.5); loglog(ax2,R(r).V*1e3,pm,'Color',cmap(r,:),'LineWidth',1.5);
end
set(ax2,'XScale','log','YScale','log'); xlim(ax2,[0.03 0.8]); set(ax2,'XTick',[0.03 0.05 0.1 0.2 0.5 0.8],'YTick',[1 2 5 10 20 50]);
xlabel(ax1,'V [L]'); ylabel(ax1,'p [bar]'); title(ax1,'linear'); xlabel(ax2,'V [L]'); ylabel(ax2,'p [bar]'); title(ax2,'log-log');
legend(ax1,compose('SOI %d°',soi),'Location','northeast','Box','off');
save_fig(f,figDir,'F2_pV');

% 3. W_i and IMEP per cycle
f = figure('Color','w','Position',[30 30 1500 680]); tl = tiledlayout(f,2,4,'TileSpacing','compact','Padding','compact');
title(tl, sup('IMEP per cycle (W_i = IMEP·V_d, V_d = 0.722 L)'),'FontWeight','bold');
for r=1:n
    ax=nexttile(tl); hold(ax,'on'); m=mean(R(r).IMEP);
    plot(ax,R(r).IMEP,'o-','Color',C.blue2,'MarkerSize',2.5,'MarkerFaceColor',C.blue2,'LineWidth',0.8);
    yline(ax,m,'--','Color',C.red,'LineWidth',1.5); ylim(ax,[0.9 1.8]);
    title(ax,sprintf('%s  (mean %.2f bar, COV %.1f%%)',ttl(r),m,100*std(R(r).IMEP)/m));
    if r>4, xlabel(ax,'Cycle'); end; if any(r==[1 5]), ylabel(ax,'IMEP [bar]'); end
end
save_fig(f,figDir,'F3_IMEP_per_cycle');

% 4. KPIs per cycle: distribution per SOI
K = {'eta','\eta_i [%] (LHV 44 MJ/kg assumed)'; 'isfc','isfc [g/kWh]'; 'isCO2','isCO_2 [g/kWh]'; 'isNOx','isNO_x [g/kWh]'};
f = figure('Color','w','Position',[30 30 1200 800]); tl = tiledlayout(f,2,2,'TileSpacing','compact','Padding','compact');
title(tl, sup('KPIs per cycle (box = 200 cycles)'),'FontWeight','bold');
for k=1:4
    ax=nexttile(tl); y=[]; gidx=[];
    for r=1:n, v=R(r).(K{k,1}); if all(isnan(v)), continue; end; y=[y v]; gidx=[gidx soi(r)*ones(1,numel(v))]; end
    boxchart(ax,gidx,y,'BoxFaceColor',C.blue2,'MarkerStyle','.','MarkerColor',C.grey);
    xlim(ax,[13.4 21.6]); xticks(ax,14:21); ylabel(ax,K{k,2}); xlabel(ax,'SOI [°bTDC]');
end
save_fig(f,figDir,'F4_KPIs_per_cycle');

function save_fig(fh,d,name)
    exportgraphics(fh,fullfile(d,[name '.pdf']),'ContentType','vector');
    exportgraphics(fh,fullfile(d,[name '.png']),'Resolution',300);
end
