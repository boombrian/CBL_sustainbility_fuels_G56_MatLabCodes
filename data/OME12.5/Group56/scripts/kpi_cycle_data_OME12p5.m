function [R, soi] = kpi_cycle_data_OME12p5(dataDir, emisFile)
%KPI_CYCLE_DATA_OME12P5 Per-cycle KPIs for every *_fdaq.txt test point in dataDir.
% Single implementation of the per-cycle calculation, shared by
%   kpi_cycles_OME12p5.m  (box plots, F1-F4)  and  kpi_overview_OME12p5.m  (error bars, E).
% Processing as in injection_sweep_OME12p5.m (drop non-finite rows, peg to the measured intake
% pressure at BDC, sgolay 15 filter, cylinder_volume.m), so the mean over the cycles reproduces
% injection_sweep_OME12.5_results.csv. Exception: Pmax here is the peak of each cycle; the CSV
% Pmax is the peak of the mean trace.
% Output R(r): ca [deg], p [bar], V [m3], W [J], IMEP [bar], Pmax [bar], eta [%],
%              isfc, isCO2, isCO, isHC, isCO2e, isNOx [g/kWh] (one value per cycle)
bara=1e5; g=1e-3; ppm=1e-6; volperc=0.01; kWhr=3.6e6; toGkWh=1/g*kWhr;
M_NO2=46.0055e-3; M_CO2=44.0095e-3; M_CO=28.0100e-3; M_HC=13.8500e-3; M_exh=28.8e-3;
GWP_CO2=1; GWP_HC=3.4; GWP_CO=0;               % as in injection_sweep_OME12p5.m
LHV=44e6;                                      % LHV assumed (HVO)
HC_factor=1;                                   % analyser "x10 vol ppm" unconfirmed
Cyl.Bore=0.104; Cyl.Stroke=0.085; Cyl.ConRod=0.1365; Cyl.CompressionRatio=21.5; Cyl.TDCangle=0;
N=1500; n_R=2; Npc=3600;                       % 0.2 deg resolution
Vd = pi/4*Cyl.Bore^2*Cyl.Stroke;

E = readtable(emisFile,'VariableNamingRule','preserve');
F = dir(fullfile(dataDir,'*_fdaq.txt'));
soi = cellfun(@(s) str2double(regexp(s,'SO(\d+)_','tokens','once')), {F.name});
[soi,o] = sort(soi); F = F(o);
R = struct();
for r = 1:numel(F)
    d = readmatrix(fullfile(dataDir,F(r).name));                         d = d(all(isfinite(d),2),:);
    s = readmatrix(fullfile(dataDir,strrep(F(r).name,'_fdaq','_sdaq'))); s = s(all(isfinite(s),2),:);
    nc = size(d,1)/Npc; ca = d(1:Npc,1); p = reshape(d(:,2),Npc,nc)*bara;
    [~,iB] = min(abs(ca+180)); p = p + (mean(s(:,4))*bara - mean(p(iB,:)));   % pegging
    p = smoothdata(p,1,'sgolay',15);
    V = cylinder_volume(ca,Cyl);
    W = zeros(1,nc); for j=1:nc, W(j) = trapz([V;V(1)],[p(:,j);p(1,j)]); end
    Pi = W*N/(60*n_R);
    % sdaq: fuel g/s | T_int C | T_exh C | p_int bar | air g/s
    mf = mean(s(:,1))*g; ma = mean(s(:,5))*g; mexh = ma+mf;
    row = E.SOI==soi(r);
    if any(row)
        X_NOx = E.NOx(row)*ppm; X_CO2 = E.CO2(row)*volperc; X_CO = E.CO(row)*volperc; X_HC = E.HC(row)*HC_factor*ppm;
    else
        [X_NOx,X_CO2,X_CO,X_HC] = deal(NaN);
    end
    R(r).SOI=soi(r); R(r).ca=ca; R(r).p=p/bara; R(r).V=V; R(r).W=W;
    R(r).IMEP = W/Vd/bara;  R(r).Pmax = max(p,[],1)/bara;
    R(r).eta  = 100*W./(mf*60*n_R/N*LHV);
    R(r).isfc = mf./Pi*toGkWh;
    R(r).isNOx = X_NOx*(M_NO2/M_exh)*mexh./Pi*toGkWh;
    R(r).isCO2 = X_CO2*(M_CO2/M_exh)*mexh./Pi*toGkWh;
    R(r).isCO  = X_CO *(M_CO /M_exh)*mexh./Pi*toGkWh;
    R(r).isHC  = X_HC *(M_HC /M_exh)*mexh./Pi*toGkWh;
    R(r).isCO2e = GWP_CO2*R(r).isCO2 + GWP_HC*R(r).isHC + GWP_CO*R(r).isCO;
end
end
