function [R, soi] = kpi_cycle_data_OME92_8(dataDir, emisFile)
%KPI_CYCLE_DATA_OME92_8 Per-cycle and mean-cycle KPIs for every *_fdaq.txt test point in dataDir.
% Processing as injection_sweep_OME12p5.m: drop non-finite rows, peg to measured intake pressure at BDC,
% sgolay(15) filter, closed-loop IMEP, aROHR with gamma 1.35, CA10/50/90 from cumulative aROHR (-30..60 deg),
% SOI detected on the 200-cycle mean injector current.
% Per-cycle fields (1 x ncyc): IMEP [bar], Pmax [bar], eta [%], isfc, isNOx, isCO2, isCO, isHC, isCO2e, isSoot [g/kWh],
%                             CA10, CA50, CA90 [deg aTDC], IgnDelay, BurnDur [deg CA]
% Mean-cycle fields: pm [bar], aROHR [J/deg], XB [-], Imean [A], CA10m/CA50m/CA90m, Pmax_m, SOI_det, FSN, Lambda
bara=1e5; g=1e-3; ppm=1e-6; volperc=0.01; toGkWh=3.6e9;      % kg/J -> g/kWh
M_NO2=46.0055e-3; M_CO2=44.0095e-3; M_CO=28.0100e-3; M_HC=13.8500e-3; M_exh=28.8e-3;
GWP_CO2=1; GWP_HC=3.4; GWP_CO=0;
LHV=44e6;                                      % LHV assumed (same as OME12.5)
HC_factor=1;                                   % analyser "x10 vol ppm" not applied
rho_ref = 1e5/(287*298.15);                    % exhaust density at AVL 415S reference (25 C, 1 bar) [kg/m3]
Cyl.Bore=0.104; Cyl.Stroke=0.085; Cyl.ConRod=0.1365; Cyl.CompressionRatio=21.5; Cyl.TDCangle=0;
N=1500; n_R=2; Npc=3600; dca=0.2; gam=1.35;
Vd = pi/4*Cyl.Bore^2*Cyl.Stroke;

E = readtable(emisFile,'VariableNamingRule','preserve');
F = dir(fullfile(dataDir,'*_fdaq.txt'));
soi = soi_from_name_OME92_8({F.name});
[soi,o] = sort(soi); F = F(o);
R = struct();
for r = 1:numel(F)
    d = readmatrix(fullfile(dataDir,F(r).name));                         d = d(all(isfinite(d),2),:);
    s = readmatrix(fullfile(dataDir,strrep(F(r).name,'_fdaq','_sdaq'))); s = s(all(isfinite(s),2),:);
    nc = floor(size(d,1)/Npc); d = d(1:nc*Npc,:);
    ca = d(1:Npc,1); p = reshape(d(:,2),Npc,nc)*bara; I = reshape(d(:,3),Npc,nc);
    [~,iB] = min(abs(ca+180)); p = p + (mean(s(:,4))*bara - mean(p(iB,:)));   % pegging
    p = smoothdata(p,1,'sgolay',15);
    V = cylinder_volume(ca,Cyl); dV = gradient(V,dca);
    W = zeros(1,nc); for j=1:nc, W(j) = trapz([V;V(1)],[p(:,j);p(1,j)]); end
    Pi = W*N/(60*n_R);
    % sdaq: fuel g/s | T_int C | T_exh C | p_int bar | air g/s
    mf = mean(s(:,1))*g; ma = mean(s(:,5))*g; mexh = ma+mf;
    row = E.SOI==soi(r);
    if any(row)
        X_NOx = E.NOx(row)*ppm; X_CO2 = E.CO2(row)*volperc; X_CO = E.CO(row)*volperc; X_HC = E.HC(row)*HC_factor*ppm;
        FSN = E.FSN(row); Lambda = E.Lambda(row);
    else
        [X_NOx,X_CO2,X_CO,X_HC,FSN,Lambda] = deal(NaN);
    end
    % soot from FSN, AVL 415S correlation: C [mg/m3] = 4.95/0.405 * FSN * exp(0.38*FSN)
    C_soot = 4.95/0.405*FSN*exp(0.38*FSN)*1e-6;                % kg/m3
    mdot_soot = C_soot*mexh/rho_ref;                           % kg/s

    % mean cycle
    pm = mean(p,2);
    dpm = [pm(2)-pm(1); (pm(3:end)-pm(1:end-2))/2; pm(end)-pm(end-1)]/dca;
    aR = gam/(gam-1)*pm.*dV + 1/(gam-1)*V.*dpm;
    iC = find(ca >= -30 & ca <= 60);
    [c10m,c50m,c90m,xb] = mfb_ca(ca,aR,iC);
    % per cycle
    dp = [p(2,:)-p(1,:); (p(3:end,:)-p(1:end-2,:))/2; p(end,:)-p(end-1,:)]/dca;
    Qc = gam/(gam-1)*p.*dV + 1/(gam-1)*V.*dp;
    [c10,c50,c90] = deal(nan(1,nc));
    for j = 1:nc, [c10(j),c50(j),c90(j)] = mfb_ca(ca,Qc(:,j),iC); end
    soiDet = detect_soi_mean(ca,I);

    R(r).SOI=soi(r); R(r).ca=ca; R(r).p=p/bara; R(r).V=V; R(r).W=W;
    R(r).IMEP = W/Vd/bara;  R(r).Pmax = max(p,[],1)/bara;
    R(r).eta  = 100*W./(mf*60*n_R/N*LHV);
    R(r).isfc = mf./Pi*toGkWh;
    R(r).isNOx = X_NOx*(M_NO2/M_exh)*mexh./Pi*toGkWh;
    R(r).isCO2 = X_CO2*(M_CO2/M_exh)*mexh./Pi*toGkWh;
    R(r).isCO  = X_CO *(M_CO /M_exh)*mexh./Pi*toGkWh;
    R(r).isHC  = X_HC *(M_HC /M_exh)*mexh./Pi*toGkWh;
    R(r).isCO2e = GWP_CO2*R(r).isCO2 + GWP_HC*R(r).isHC + GWP_CO*R(r).isCO;
    R(r).isSoot = mdot_soot./Pi*toGkWh;
    R(r).CA10 = c10; R(r).CA50 = c50; R(r).CA90 = c90;
    R(r).IgnDelay = c10 - soiDet; R(r).BurnDur = c90 - c10;
    R(r).pm = pm/bara; R(r).aROHR = aR; R(r).XB = xb; R(r).Imean = mean(I,2);
    R(r).CA10m = c10m; R(r).CA50m = c50m; R(r).CA90m = c90m; R(r).Pmax_m = max(pm)/bara;
    R(r).SOI_det = soiDet; R(r).FSN = FSN; R(r).Lambda = Lambda;
    R(r).mdot_fuel = mf/g; R(r).mdot_air = ma/g;
end
end

function [c10,c50,c90,xbFull] = mfb_ca(ca,q,iC)
Q = cumtrapz(ca(iC), q(iC)); [~,iMax] = max(Q); [~,iMin] = min(Q(1:iMax));
Q = Q - Q(iMin); XB = Q/max(Q); idx = (1:numel(XB))';
c = nan(1,3); x = [0.1 0.5 0.9];
for k = 1:3
    kk = find(XB >= x(k) & idx >= iMin, 1);
    if ~isempty(kk), c(k) = ca(iC(kk)); end
end
c10 = c(1); c50 = c(2); c90 = c(3);
xbFull = zeros(numel(ca),1); xbFull(iC) = XB;
end

function SOI = detect_soi_mean(Ca, I)
% first crossing of 50 % of the peak of the mean injector current, -40..10 deg aTDC
iW = find(Ca >= -40 & Ca <= 10);
Im = mean(I(iW,:), 2) - median(mean(I,2));
thr = 0.5*max(Im); k = find(Im > thr, 1);
SOI = interp1(Im(k-1:k), Ca(iW(k-1:k)), thr);
end
