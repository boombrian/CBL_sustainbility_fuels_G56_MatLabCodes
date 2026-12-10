
% Parameters that get tuned (5):
%     gamma  : effective specific heat ratio (also absorbs heat loss)
%     SOC    : start of combustion [deg]
%     dur    : burn duration [deg]
%     m      : Wiebe shape factor
%     Q      : total heat released per cycle [J]

clear; clc; close all;
scriptDir = fileparts(mfilename('fullpath'));
addpath(scriptDir);
dataFolder = fullfile(scriptDir, '..', 'Group 56 HVO');

%CHOOSE RUN!
runName = '20261127_0000000_group36_HVO_2_20';    % SOI 20
% runName = '20261127_0000003_group36_HVO_2_14';  % SOI 14

% How much each curve counts in the total error (1 = equal importance)
wP = 1;     % weight of the pressure curve
wA = 1;     % weight of the aROHR curve  (0 = ignore aROHR)

% Engine - copied from injection_sweep.m script
mm = 1e-3;  bara = 1e5;
Cyl.Bore = 104*mm;  Cyl.Stroke = 85*mm;  Cyl.ConRod = 136.5*mm;
Cyl.CompressionRatio = 21.5;  Cyl.TDCangle = 0;

% Load data (as in injection_sweep.m)
NptsPerCycle = 3600;
dataIn = readmatrix(fullfile(dataFolder, [runName '_fdaq.txt']));
dataIn = dataIn(all(isfinite(dataIn), 2), :);
Ncycles = size(dataIn,1)/NptsPerCycle;
CaVec = dataIn(1:NptsPerCycle, 1);
p = reshape(dataIn(:,2), NptsPerCycle, Ncycles) * bara;

slowIn = readmatrix(fullfile(dataFolder, [runName '_sdaq.txt']));
slowIn = slowIn(all(isfinite(slowIn), 2), :);
p_intake = mean(slowIn(:,4)) * bara;              % measured intake pressure

pMean = mean(p, 2);                                % average cycle
[~, iBDC] = min(abs(CaVec + 180));
pMean = pMean + (p_intake - pMean(iBDC));          % pegging at -180 deg
pMean = sgolayfilt(pMean, 2, 15);                  % smoothing

% Define window
CA_start = -165;  CA_end = 130;                    % [deg] (assumed, adjust if known)
win = CaVec >= CA_start & CaVec <= CA_end;
ca   = CaVec(win);
pExp = pMean(win);
V    = cylinder_volume(ca, Cyl);
dVdCa = gradient(V, ca);

% Experimental aROHR (same formula as injection_sweep.m)
aExp  = ahrr(ca, pExp, V);
aWin  = ca >= -30 & ca <= 60;                      % compare aROHR only around combustion

% Starting guess and allowed range
%            gamma   SOC   dur   m     Q
x0   = [     1.33   -3     25    1.5   300 ];
xMin = [     1.20  -15      5    0.2    50 ];
xMax = [     1.45    5     80    4     600 ];

% Minimise the error with fminsearch
data = struct('ca',ca,'V',V,'dVdCa',dVdCa,'pExp',pExp,'aExp',aExp,'aWin',aWin,'wP',wP,'wA',wA);
cost = @(x) errorFun(x, xMin, xMax, data);
options = optimset('Display','iter','MaxFunEvals',3000,'MaxIter',3000,'TolX',1e-4,'TolFun',1e-6);
xBest = fminsearch(cost, x0, options);

% Plot results
pSim = simulate(xBest, ca, V, dVdCa, pExp(1));
aSim = ahrr(ca, pSim, V);                          % aROHR of the simulated pressure
rms_p = sqrt(mean((pSim - pExp).^2))/bara;
rms_a = sqrt(mean((aSim(aWin) - aExp(aWin)).^2));
fprintf('\nBest parameters:\n');
fprintf('  gamma = %.3f\n  SOC   = %.2f deg\n  dur   = %.1f deg\n  m     = %.2f\n  Q     = %.0f J\n', xBest);
fprintf('RMS pressure error = %.3f bar\n', rms_p);
fprintf('RMS aROHR error    = %.2f J/deg (peak exp = %.1f J/deg)\n', rms_a, max(aExp(aWin)));
fprintf('Pmax exp = %.1f bar, sim = %.1f bar\n', max(pExp)/bara, max(pSim)/bara);

figure('Color','w','Position',[100 100 1300 450]);
subplot(1,3,1);
plot(ca, pExp/bara, 'b', 'LineWidth', 2); hold on;
plot(ca, pSim/bara, 'r--', 'LineWidth', 2);
xlabel('Crank angle [deg]'); ylabel('p [bar]'); grid on;
legend('Experiment','Simulation'); title('Pressure vs crank angle');
subplot(1,3,2);
plot(ca, pExp/bara, 'b', 'LineWidth', 2); hold on;
plot(ca, pSim/bara, 'r--', 'LineWidth', 2);
xlim([-30 60]); xlabel('Crank angle [deg]'); ylabel('p [bar]'); grid on;
title(sprintf('Pressure zoom (RMS = %.2f bar)', rms_p));
subplot(1,3,3);
plot(ca, aExp, 'b', 'LineWidth', 2); hold on;
plot(ca, aSim, 'r--', 'LineWidth', 2);
xlim([-30 60]); xlabel('Crank angle [deg]'); ylabel('aROHR [J/deg]'); grid on;
legend('Experiment','Simulation'); title('Apparent heat release rate');

% Functions for script
function pSim = simulate(x, ca, V, dVdCa, p0)
    gamma = x(1); SOC = x(2); dur = x(3); m = x(4); Q = x(5);
    z  = max((ca - SOC)/dur, 0);
    xb = 1 - exp(-6.908 * z.^(m+1));               % Wiebe: burned fraction
    dQdCa = gradient(xb, ca) * Q;                  % [J/deg]
    dCa = ca(2) - ca(1);
    pSim = zeros(size(ca));
    pSim(1) = p0;                                  % start from the measured pressure
    for i = 1:numel(ca)-1
        dpdCa = -gamma*pSim(i)/V(i)*dVdCa(i) + (gamma-1)/V(i)*dQdCa(i);
        pSim(i+1) = pSim(i) + dpdCa*dCa;           % Euler step
    end
end

function a = ahrr(ca, p, V)
    % Apparent rate of heat release [J/deg], same formula as injection_sweep.m
    g = 1.35;
    a = (g/(g-1))*p.*gradient(V, ca) + (1/(g-1))*V.*gradient(p, ca);
end

function E = errorFun(x, xMin, xMax, d)
    xc = min(max(x, xMin), xMax);                  % keep parameters inside limits
    pSim = simulate(xc, d.ca, d.V, d.dVdCa, d.pExp(1));
    aSim = ahrr(d.ca, pSim, d.V);
    % Each error is divided by the size of its curve, so pressure [Pa] and
    % aROHR [J/deg] can be added fairly (both become "fraction of the peak").
    Ep = sqrt(mean((pSim - d.pExp).^2)) / max(d.pExp);
    Ea = sqrt(mean((aSim(d.aWin) - d.aExp(d.aWin)).^2)) / max(d.aExp(d.aWin));
    E  = d.wP*Ep + d.wA*Ea;
    E  = E + 10*sum(((x - xc)./(xMax - xMin)).^2); % penalty if fminsearch leaves the limits
end
