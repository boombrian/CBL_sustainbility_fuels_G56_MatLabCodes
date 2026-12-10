%% Final report figure set (6 figures), OME12.5 SOI sweep
clear; close all;
here = fileparts(mfilename('fullpath'));
addpath(here, fullfile(here,'..','..','..','..','MATLAB'));   % cylinder_volume.m (repo MATLAB folder)
dataDir = fullfile(here,'..','raw_data'); out = fullfile(here,'..','figures'); if ~exist(out,'dir'), mkdir(out); end
T = readtable(fullfile(here,'..','data','others','OME12.5_recorded_plus_calculated.csv'),'VariableNamingRule','preserve');
S = readtable(fullfile(here,'..','data','others','injection_sweep_OME12.5_results.csv'));
E = readtable(fullfile(here,'..','data','emissions_OME12.5_IMEP1.35.csv'));
lo = T.IMEP_target_bar==1.35; hi = T.IMEP_target_bar==3.5;
gasBad = lo & T.SOI_deg_BTDC==14;            % purge reading
for v = {'gas_NOx_ppm','gas_lambda','gas_CO2_vol'}, T.(v{1})(gasBad) = NaN; end

% CA50 = LabVIEW value; 1.35 bar SOI17 glitch replaced by linear fit (open marker)
ca50 = T.screen_CA50_deg_ATDC; est = lo & T.SOI_deg_BTDC==17;
ok = lo & ~est; c1 = polyfit(T.SOI_deg_BTDC(ok), ca50(ok), 1); ca50(est) = polyval(c1, 17);
c2 = polyfit(T.SOI_deg_BTDC(hi), ca50(hi), 1);

C.blue=[15 77 146]/255; C.blue2=[55 117 186]/255; C.red=[182 67 66]/255; C.teal=[66 148 158]/255; C.violet=[154 77 142]/255; C.grey=[207 206 206]/255;
set(groot,'defaultAxesFontName','Arial','defaultAxesFontSize',12,'defaultAxesLineWidth',1.4,'defaultAxesTickDir','out', ...
    'defaultAxesBox','off','defaultLineLineWidth',2,'defaultLegendBox','off');
sub = 'OME12.5, 1500 rpm';

%% per-cycle KPIs (1.35 bar)
bara=1e5; g=1e-3; ppm=1e-6; volperc=0.01; toG=3.6e9; LHV=44e6; M_NO2=46.0055e-3; M_CO2=44.0095e-3; M_exh=28.8e-3;
B=0.104; St=0.085; L=0.1365; rc=21.5; a=St/2; Vd=pi/4*B^2*St; Vc=Vd/(rc-1); N=1500;
F = dir(fullfile(dataDir,'*_fdaq.txt')); soi = cellfun(@(s) str2double(regexp(s,'SO(\d+)_','tokens','once')),{F.name});
[soi,o] = sort(soi); F = F(o); n = numel(F);
cmap = interp1([0 1],[C.blue2;C.red],linspace(0,1,n));
K = struct('eta',{},'isfc',{},'isNOx',{},'isCO2',{});
for r = 1:n
    d = readmatrix(fullfile(dataDir,F(r).name)); s = readmatrix(fullfile(dataDir,strrep(F(r).name,'_fdaq','_sdaq')));
    nc = size(d,1)/3600; ca = d(1:3600,1); p = reshape(d(:,2),3600,nc);
    [~,iB] = min(abs(ca+180)); p = smoothdata(p + (mean(s(:,4)) - mean(p(iB,:))),1,'sgolay',15)*bara;
    th = deg2rad(ca); V = Vc + pi/4*B^2*(L+a-a*cos(th)-sqrt(L^2-(a*sin(th)).^2));
    W = zeros(1,nc); for j=1:nc, W(j) = trapz([V;V(1)],[p(:,j);p(1,j)]); end
    Pi = W*N/120; mf = mean(s(:,1))*g; ma = mean(s(:,5))*g; row = E.SOI==soi(r);
    pm = mean(p,2); P(:,r) = pm/bara;
    Q(:,r) = 1.35/0.35*pm.*gradient(V,0.2) + 1/0.35*V.*gradient(pm,0.2);
    K(r).eta = 100*W./(mf*120/N*LHV); K(r).isfc = mf./Pi*toG;
    K(r).isNOx = E.NOx(row)*ppm*(M_NO2/M_exh)*(ma+mf)./Pi*toG;
    K(r).isCO2 = E.CO2(row)*volperc*(M_CO2/M_exh)*(ma+mf)./Pi*toG;
end
x = ca50(lo); xl = 'CA50 [°aTDC]';
ms = @(f) [arrayfun(@(k) mean(K(k).(f)),1:n)' arrayfun(@(k) std(K(k).(f)),1:n)'];

%% Fig 1: pressure + aROHR
f = figure('Color','w','Position',[50 50 1100 430]); tl = tiledlayout(f,1,2,'TileSpacing','compact','Padding','compact');
title(tl,[sub ', IMEP 1.35 bar: combustion'],'FontWeight','bold');
ax = nexttile(tl); hold on; for r=1:n, plot(ax,ca,P(:,r),'Color',cmap(r,:)); end
xlim(ax,[-30 50]); xlabel(ax,'Crank angle [°aTDC]'); ylabel(ax,'p_{cyl} [bar]'); title(ax,'(a) Mean cylinder pressure');
ax = nexttile(tl); hold on; for r=1:n, plot(ax,ca,Q(:,r),'Color',cmap(r,:)); end
xlim(ax,[-20 40]); yline(ax,0,'Color',C.grey,'LineWidth',1); xlabel(ax,'Crank angle [°aTDC]'); ylabel(ax,'aROHR [J/°]'); title(ax,'(b) Apparent rate of heat release');
legend(ax,compose('SOI %d° bTDC',soi),'FontSize',9,'Location','northeast');
save_fig(f,out,'1_combustion_traces');

%% Fig 2: SOI -> CA50 map + ignition delay / burn duration
f = figure('Color','w','Position',[50 50 1100 430]); tl = tiledlayout(f,1,2,'TileSpacing','compact','Padding','compact');
title(tl,[sub ': combustion phasing'],'FontWeight','bold');
ax = nexttile(tl); hold on;
h1 = scatter(ax,T.SOI_deg_BTDC(ok),ca50(ok),55,C.blue,'filled','o');
h2 = scatter(ax,T.SOI_deg_BTDC(hi),ca50(hi),55,C.red,'filled','s');
plot(ax,[14 21],polyval(c1,[14 21]),'--','Color',C.blue,'LineWidth',1.4); plot(ax,[14 17],polyval(c2,[14 17]),'--','Color',C.red,'LineWidth',1.4);
text(ax,14.3,0.9,sprintf('CA50 = %.2f·SOI + %.2f',c1),'Color',C.blue,'FontSize',11);
text(ax,14.3,8.7,sprintf('CA50 = %.2f·SOI + %.2f',c2),'Color',C.red,'FontSize',11);
xlabel(ax,'SOI [°bTDC]'); ylabel(ax,'CA50 [°aTDC]'); title(ax,'(a) CA50 vs SOI'); legend(ax,[h1 h2],{'IMEP 1.35 bar','IMEP 3.5 bar'},'Location','northeast');
ax = nexttile(tl); hold on;
plot(ax,S.SOI,S.IgnDelay,'-o','Color',C.teal,'MarkerFaceColor',C.teal); plot(ax,S.SOI,S.CA90-S.CA10,'-s','Color',C.violet,'MarkerFaceColor',C.violet);
xlabel(ax,'SOI [°bTDC]'); ylabel(ax,'Duration [°CA]'); title(ax,'(b) Ignition delay & burn duration (1.35 bar)');
legend(ax,{'ignition delay (CA10 − SOI_{detected})','burn duration (CA90 − CA10)'},'Location','southeast');
save_fig(f,out,'2_combustion_phasing');

%% Fig 3: measured NOx and FSN vs CA50, both loads
f = figure('Color','w','Position',[50 50 1100 430]); tl = tiledlayout(f,1,2,'TileSpacing','compact','Padding','compact');
title(tl,[sub ': raw emissions vs combustion phasing'],'FontWeight','bold');
vv = {'gas_NOx_ppm','NO_x [ppm]','(a) NO_x'; 'smoke_FSN_mean','FSN [-]','(b) Smoke'};
for k=1:2
    ax = nexttile(tl); hold on;
    plot(ax,ca50(lo),T.(vv{k,1})(lo),'-o','Color',C.blue,'MarkerFaceColor',C.blue);
    plot(ax,ca50(hi),T.(vv{k,1})(hi),'-s','Color',C.red,'MarkerFaceColor',C.red);
    plot(ax,ca50(est),T.(vv{k,1})(est),'o','Color',C.blue,'MarkerFaceColor','w','MarkerSize',8);
    xlabel(ax,xl); ylabel(ax,vv{k,2}); title(ax,vv{k,3});
end
legend(ax,{'IMEP 1.35 bar','IMEP 3.5 bar','CA50 from fit'},'Location','southeast');
save_fig(f,out,'3_NOx_FSN_vs_CA50');

%% Fig 4: NOx-soot trade-off
f = figure('Color','w','Position',[50 50 620 460]); hold on;
plot(T.gas_NOx_ppm(lo),T.smoke_FSN_mean(lo),'-o','Color',C.blue,'MarkerFaceColor',C.blue);
plot(T.gas_NOx_ppm(hi),T.smoke_FSN_mean(hi),'-s','Color',C.red,'MarkerFaceColor',C.red);
idx = find(~isnan(T.gas_NOx_ppm) & ~isnan(T.smoke_FSN_mean));
for i = idx', text(T.gas_NOx_ppm(i)+6,T.smoke_FSN_mean(i)+0.0015,sprintf('%d°',T.SOI_deg_BTDC(i)),'FontSize',9,'Color',[.3 .3 .3]); end
xlabel('NO_x [ppm]'); ylabel('FSN [-]'); title({[sub ': NO_x–soot trade-off'],'(labels = SOI °bTDC)'}); legend({'IMEP 1.35 bar','IMEP 3.5 bar'},'Location','northeast');
save_fig(f,out,'4_NOx_soot_tradeoff');

%% Fig 5: specific emission KPIs vs CA50 (1.35 bar)
f = figure('Color','w','Position',[50 50 1100 430]); tl = tiledlayout(f,1,2,'TileSpacing','compact','Padding','compact');
title(tl,[sub ', IMEP 1.35 bar: indicated specific emissions (mean ± 1σ over 200 cycles)'],'FontWeight','bold');
ax = nexttile(tl); m = ms('isNOx'); errorbar(ax,x,m(:,1),m(:,2),'-o','Color',C.red,'MarkerFaceColor',C.red,'CapSize',4);
xlim(ax,[0 7]); xlabel(ax,xl); ylabel(ax,'isNO_x [g/kWh]'); title(ax,'(a) isNO_x');
ax = nexttile(tl); m = ms('isCO2'); errorbar(ax,x,m(:,1),m(:,2),'-o','Color',C.teal,'MarkerFaceColor',C.teal,'CapSize',4);
xlim(ax,[0 7]); xlabel(ax,xl); ylabel(ax,'isCO_2 [g/kWh]'); title(ax,'(b) isCO_2');
save_fig(f,out,'5_specific_emissions_vs_CA50');

%% Fig 6: efficiency & stability vs CA50 (1.35 bar)
f = figure('Color','w','Position',[50 50 1300 420]); tl = tiledlayout(f,1,3,'TileSpacing','compact','Padding','compact');
title(tl,[sub ', IMEP 1.35 bar: efficiency & stability (mean ± 1σ over 200 cycles)'],'FontWeight','bold');
ax = nexttile(tl); m = ms('eta'); errorbar(ax,x,m(:,1),m(:,2),'-o','Color',C.blue,'MarkerFaceColor',C.blue,'CapSize',4);
xlabel(ax,xl); ylabel(ax,'\eta_i [%]'); title(ax,'(a) \eta_i (LHV 44 MJ/kg assumed)');
ax = nexttile(tl); m = ms('isfc'); errorbar(ax,x,m(:,1),m(:,2),'-o','Color',C.blue2,'MarkerFaceColor',C.blue2,'CapSize',4);
xlim(ax,[0 7]); xlabel(ax,xl); ylabel(ax,'isfc [g/kWh]'); title(ax,'(b) isfc');
ax = nexttile(tl); plot(ax,x,S.COV,'-o','Color',C.violet,'MarkerFaceColor',C.violet); yline(ax,5,'--','5 %','Color',C.grey,'LineWidth',1.3);
xlabel(ax,xl); ylabel(ax,'COV_{IMEP} [%]'); title(ax,'(c) Cycle-to-cycle variation');
save_fig(f,out,'6_efficiency_stability_vs_CA50');

function save_fig(fh,d,name)
    exportgraphics(fh,fullfile(d,[name '.pdf']),'ContentType','vector');
    exportgraphics(fh,fullfile(d,[name '.png']),'Resolution',300);
end
