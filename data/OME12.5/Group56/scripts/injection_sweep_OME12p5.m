%% injection_sweep_OME12p5.m
% Refined version of MATLAB/injection_sweep.m (G56 repo, SSA 5) for the OME12.5 sweep.
% Changes vs repo version:
%   1. mdot_air read from sdaq column 5 (repo used column 2 = intake temperature!)
%   2. CO converted with volperc (analyzer shows vol%), repo used ppm
%   3. pegging to the measured intake pressure (sdaq column 4) instead of fixed 1.0 bar
%   4. run list built from the file names, emissions read from emissions_OME12.5_IMEP1.35.csv
%   5. actual SOI from injector current (detect_soi.m, Example Data Set) + ignition delay
%   6. MFB + CA10/CA50/CA90 (Simple.m) and publication-style exported figures
clear; clc; close all;
here     = fileparts(mfilename('fullpath'));
addpath(here, fullfile(here,'..','..','..','..','MATLAB'));   % cylinder_volume.m (repo MATLAB folder)
dataDir  = fullfile(here,'..','raw_data');
emisFile = fullfile(here,'..','data','emissions_OME12.5_IMEP1.35.csv');
figDir   = fullfile(here,'..','figures'); if ~exist(figDir,'dir'), mkdir(figDir); end
fuelName = 'OME12.5'; imepTarget = 1.35;

%% Units, constants
dm = 0.1; bara = 1e5; kWhr = 1000*3600; volperc = 0.01; ppm = 1e-6; g = 1e-3; mm = 1e-3;
M_NO2 = 46.0055e-3; M_CO2 = 44.0095e-3; M_CO = 28.0100e-3; M_HC = 13.8500e-3; M_exh = 28.8e-3;
GWP_CO2 = 1; GWP_HC = 3.4; GWP_CO = 0;          % as in repo
CaResolution = 0.2;
Cyl.Bore = 104*mm; Cyl.Stroke = 85*mm; Cyl.ConRod = 136.5*mm; Cyl.CompressionRatio = 21.5; Cyl.TDCangle = 0;
N = 1500; n_R = 2;

% ---- ASSUMPTIONS, confirm before reporting ----
LHV       = 44.0e6;   % [J/kg] HVO value from repo. OME12.5 blend LHV unknown -> eta_i provisional
HC_factor = 1;        % analyzer panel says "x10 vol ppm"; set to 10 once confirmed

%% Runs from file names
F = dir(fullfile(dataDir, '*_fdaq.txt'));
soiList = zeros(numel(F),1);
for k = 1:numel(F)
    t = regexp(F(k).name, 'SOI?(\d+(?:_\d)?)_fdaq', 'tokens', 'once');
    soiList(k) = str2double(strrep(t{1}, '_', '.'));
end
[soiList, ord] = sort(soiList); F = F(ord); Nruns = numel(F);
E = readtable(emisFile, 'VariableNamingRule', 'preserve');

NptsPerCycle = round(720/CaResolution);
fn = {'SOI','IMEP','COV','P_i','eta_i','isfc','isCO2','isCO2e','isNOx','isCO','isHC','FSN','Lambda', ...
      'CA10','CA50','CA90','Pmax','SOI_det','IgnDelay'};
for f = fn, sweep.(f{1}) = nan(1,Nruns); end
pMeanAll = zeros(NptsPerCycle,Nruns); aROHRAll = pMeanAll; XBAll = pMeanAll; IAll = pMeanAll;

%% Sweep
for r = 1:Nruns
    soi = soiList(r);
    d = readmatrix(fullfile(dataDir, F(r).name));  d = d(all(isfinite(d),2),:);
    s = readmatrix(fullfile(dataDir, strrep(F(r).name,'_fdaq','_sdaq'))); s = s(all(isfinite(s),2),:);
    Ncyc = size(d,1)/NptsPerCycle;
    Ca = reshape(d(:,1), NptsPerCycle, Ncyc); CaVec = Ca(:,1);
    p  = reshape(d(:,2), NptsPerCycle, Ncyc) * bara;
    I  = reshape(d(:,3), NptsPerCycle, Ncyc);

    % sdaq: fuel g/s | T_int C | T_exh C | p_int bar | air g/s
    meas.mdot_f   = mean(s(:,1),'omitnan') * g;
    meas.mdot_air = mean(s(:,5),'omitnan') * g;      % FIX 1
    p_intake      = mean(s(:,4),'omitnan') * bara;   % FIX 3

    row = E.SOI == soi;
    if any(row)
        meas.FSN = E.FSN(row);  meas.Lambda = E.Lambda(row);
        meas.X_CO  = E.CO(row)  * volperc;            % FIX 2
        meas.X_CO2 = E.CO2(row) * volperc;
        meas.X_HC  = E.HC(row)  * HC_factor * ppm;
        meas.X_NOx = E.NOx(row) * ppm;
    else
        [meas.FSN, meas.Lambda, meas.X_CO, meas.X_CO2, meas.X_HC, meas.X_NOx] = deal(NaN);
    end

    % pegging + filtering
    [~, iBDC] = min(abs(CaVec + 180));
    p = p + (p_intake - mean(p(iBDC,:)));
    if exist('sgolayfilt','file'), p = smoothdata(p, 1, 'sgolay', 15);
    else, p = smoothdata(p, 1, 'sgolay', 15); end

    V  = cylinder_volume(CaVec, Cyl);
    Vd = pi/4*Cyl.Bore^2*Cyl.Stroke;

    W_i = zeros(1,Ncyc); Vloop = [V; V(1)];
    for j = 1:Ncyc, W_i(j) = trapz(Vloop, [p(:,j); p(1,j)]); end
    IMEP = W_i/Vd; P_i = W_i*N/(60*n_R);
    m_f_cyc = meas.mdot_f*60*n_R/N;
    eta_i = W_i./(m_f_cyc*LHV); isfc = meas.mdot_f./P_i;

    mdot_exh = meas.mdot_air + meas.mdot_f;
    isNOx = meas.X_NOx*(M_NO2/M_exh)*mdot_exh./P_i;
    isCO2 = meas.X_CO2*(M_CO2/M_exh)*mdot_exh./P_i;
    isCO  = meas.X_CO *(M_CO /M_exh)*mdot_exh./P_i;
    isHC  = meas.X_HC *(M_HC /M_exh)*mdot_exh./P_i;

    % aROHR, MFB, CA10/50/90
    pMean = mean(p,2); gam = 1.35;
    aROHR = gam/(gam-1)*pMean.*gradient(V,CaResolution) + 1/(gam-1)*V.*gradient(pMean,CaResolution);
    iC = find(CaVec >= -30 & CaVec <= 60);
    Q = cumtrapz(CaVec(iC), aROHR(iC)); [~,iMin] = min(Q(1:find(Q==max(Q),1)));
    Q = Q - Q(iMin); XB = Q/max(Q);
    caX = @(x) CaVec(iC(find(XB >= x & (1:numel(XB))' >= iMin, 1)));
    xb = zeros(NptsPerCycle,1); xb(iC) = XB;

    % actual SOI from injector current. detect_soi.m (repo) works per cycle, but single-cycle
    % current has noise spikes >1 A in ~60% of cycles -> detect on the 200-cycle mean trace.
    soiDet = detect_soi_mean(CaVec, I);

    toGkWh = 1/g*kWhr;
    sweep.SOI(r) = soi; sweep.IMEP(r) = mean(IMEP)/bara; sweep.COV(r) = 100*std(IMEP)/mean(IMEP);
    sweep.P_i(r) = mean(P_i)/1e3; sweep.eta_i(r) = mean(eta_i)*100; sweep.isfc(r) = mean(isfc)*toGkWh;
    sweep.isCO2(r) = mean(isCO2)*toGkWh; sweep.isNOx(r) = mean(isNOx)*toGkWh;
    sweep.isCO(r) = mean(isCO)*toGkWh; sweep.isHC(r) = mean(isHC)*toGkWh;
    sweep.isCO2e(r) = GWP_CO2*sweep.isCO2(r) + GWP_HC*sweep.isHC(r) + GWP_CO*sweep.isCO(r);
    sweep.FSN(r) = meas.FSN; sweep.Lambda(r) = meas.Lambda;
    sweep.CA10(r) = caX(0.1); sweep.CA50(r) = caX(0.5); sweep.CA90(r) = caX(0.9);
    sweep.Pmax(r) = max(pMean)/bara;
    sweep.SOI_det(r) = soiDet;               % [deg aTDC], negative = bTDC
    sweep.IgnDelay(r) = sweep.CA10(r) - sweep.SOI_det(r);      % [deg CA]
    pMeanAll(:,r) = pMean/bara; aROHRAll(:,r) = aROHR; XBAll(:,r) = xb; IAll(:,r) = mean(I,2);
end

%% Summary table
S = struct2table(structfun(@(x) x(:), sweep, 'UniformOutput', false));
disp(S(:, {'SOI','SOI_det','IgnDelay','CA10','CA50','CA90','IMEP','COV','eta_i','isfc','isNOx','isCO2e','FSN','Lambda'}));
writetable(S, fullfile(here,'..','data','others','injection_sweep_OME12.5_results.csv'));

%% Figures (scientific-figure-making style)
C.blue = [15 77 146]/255; C.blue2 = [55 117 186]/255; C.red = [182 67 66]/255;
C.teal = [66 148 158]/255; C.violet = [154 77 142]/255; C.grey = [207 206 206]/255;
set(groot,'defaultAxesFontName','Arial','defaultAxesFontSize',12,'defaultAxesLineWidth',1.5, ...
    'defaultAxesTickDir','out','defaultAxesBox','off','defaultLineLineWidth',2,'defaultLegendBox','off');
cmap = interp1([0 1],[C.blue2; C.red],linspace(0,1,Nruns));
lbl = compose('SOI %g°', soiList);
sup = sprintf('%s, IMEP %.2f bar, %d rpm', fuelName, imepTarget, N);
X = sweep.SOI; xl = 'SOI [°bTDC]';
pl = @(ax,y,c,m) plot(ax, X, y, ['-' m], 'Color', c, 'MarkerFaceColor', c, 'MarkerSize', 6);

% Fig A: pressure, aROHR, MFB, injector current
fA = figure('Color','w','Position',[50 50 1100 760]);
tl = tiledlayout(fA,2,2,'TileSpacing','compact','Padding','compact'); title(tl, sup,'FontWeight','bold');
ttl = {'Mean cylinder pressure','p [bar]',pMeanAll,[-30 50]; 'Apparent rate of heat release','aROHR [J/°]',aROHRAll,[-20 40]; ...
       'Mass fraction burned','MFB [-]',XBAll,[-10 40]; 'Injector current (mean cycle)','I [A]',IAll,[-30 10]};
for t = 1:4
    ax = nexttile(tl); hold(ax,'on');
    for r = 1:Nruns, plot(ax, CaVec, ttl{t,3}(:,r), 'Color', cmap(r,:), 'LineWidth', 1.6); end
    xlim(ax, ttl{t,4}); xlabel(ax,'Crank angle [°aTDC]'); ylabel(ax, ttl{t,2}); title(ax, ttl{t,1});
    if t == 3, yline(ax,[0.1 0.5 0.9],':','Color',C.grey,'LineWidth',1); end
    if t == 2, legend(ax, lbl, 'Location','northeast','FontSize',9); end
end
save_fig(fA, figDir, 'A_traces');

% Fig B: injection & combustion timing
fB = figure('Color','w','Position',[50 50 1100 380]);
tl = tiledlayout(fB,1,3,'TileSpacing','compact','Padding','compact'); title(tl, sup,'FontWeight','bold');
ax = nexttile(tl); pl(ax, -sweep.SOI_det, C.blue, 'o'); hold(ax,'on');
plot(ax, X([1 end]), X([1 end]), '--', 'Color', C.grey, 'LineWidth', 1.2);
xlabel(ax, xl); ylabel(ax,'Detected SOI [°bTDC]'); title(ax,'Commanded vs detected SOI'); legend(ax,{'detected','1:1'},'Location','northwest');
ax = nexttile(tl); hold(ax,'on');
pl(ax, sweep.CA10, C.blue2, 'o'); pl(ax, sweep.CA50, C.blue, 's'); pl(ax, sweep.CA90, C.red, '^');
xlabel(ax, xl); ylabel(ax,'Crank angle [°aTDC]'); title(ax,'Combustion phasing'); legend(ax,{'CA10','CA50','CA90'},'Location','east');
ax = nexttile(tl); hold(ax,'on');
pl(ax, sweep.IgnDelay, C.teal, 'o'); pl(ax, sweep.CA90-sweep.CA10, C.violet, 's');
xlabel(ax, xl); ylabel(ax,'Duration [°CA]'); title(ax,'Ignition delay & burn duration'); legend(ax,{'CA10 − SOI_{det}','CA90 − CA10'},'Location','best');
save_fig(fB, figDir, 'B_timing');

% Fig C: performance & NOx (repo tab 3)
fC = figure('Color','w','Position',[50 50 900 680]);
tl = tiledlayout(fC,2,2,'TileSpacing','compact','Padding','compact'); title(tl, sup,'FontWeight','bold');
ax = nexttile(tl); pl(ax, sweep.eta_i, C.blue, 'o'); ylabel(ax,'\eta_i [%]'); title(ax, sprintf('Indicated efficiency (LHV %.0f MJ/kg, assumed)', LHV/1e6));
ax = nexttile(tl); pl(ax, sweep.isfc, C.blue2, '^'); ylabel(ax,'isfc [g/kWh]'); title(ax,'Indicated specific fuel consumption');
ax = nexttile(tl); pl(ax, sweep.isNOx, C.red, 'd'); ylabel(ax,'isNO_x [g/kWh]'); title(ax,'Indicated specific NO_x');
ax = nexttile(tl); pl(ax, sweep.COV, C.violet, 's'); ylabel(ax,'COV_{IMEP} [%]'); title(ax,'Cycle-to-cycle variation');
for ax = findall(fC,'Type','axes')', xlabel(ax, xl); end
save_fig(fC, figDir, 'C_performance');

% Fig D: emissions & CO2e (repo tab 4)
fD = figure('Color','w','Position',[50 50 900 680]);
tl = tiledlayout(fD,2,2,'TileSpacing','compact','Padding','compact'); title(tl, sup,'FontWeight','bold');
ax = nexttile(tl); pl(ax, sweep.isCO2e, C.teal, 'o'); ylabel(ax,'isCO_2e [g/kWh]'); title(ax,'Specific CO_2-equivalent');
ax = nexttile(tl); pl(ax, sweep.FSN, C.blue, 's'); ylabel(ax,'FSN [-]'); title(ax,'Filter smoke number');
ax = nexttile(tl); pl(ax, sweep.isHC, C.red, '^'); ylabel(ax,'isHC [g/kWh]'); title(ax,'Specific unburned HC');
ax = nexttile(tl); pl(ax, sweep.Lambda, C.blue2, 'd'); ylabel(ax,'\lambda [-]'); title(ax,'Air excess ratio');
for ax = findall(fD,'Type','axes')', xlabel(ax, xl); end
save_fig(fD, figDir, 'D_emissions');

function SOI = detect_soi_mean(Ca, I)
    % first crossing of 50 % of the peak of the mean injector current, -40..10 deg aTDC
    iW = find(Ca >= -40 & Ca <= 10);
    Im = mean(I(iW,:), 2) - median(mean(I,2));
    thr = 0.5*max(Im); k = find(Im > thr, 1);
    SOI = interp1(Im(k-1:k), Ca(iW(k-1:k)), thr);
end

function save_fig(fh, d, name)
    exportgraphics(fh, fullfile(d,[name '.pdf']), 'ContentType','vector');
    exportgraphics(fh, fullfile(d,[name '.png']), 'Resolution',300);
end
