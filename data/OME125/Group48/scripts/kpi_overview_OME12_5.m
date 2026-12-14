%% KPI overview: one panel per KPI vs SOI, all three loads (mean ± 1σ over 200 cycles where a per-cycle value exists)
clear; close all;
here = fileparts(mfilename('fullpath'));
addpath(here, fullfile(here,'..','..','..','..','MATLAB'));    % helpers + cylinder_volume.m
figDir = fullfile(here,'..','figures'); if ~exist(figDir,'dir'), mkdir(figDir); end
D = load_loads_OME12_5(here);
S = style_OME12_5(11);
% per-cycle field | y-label | type ('c' = per-cycle -> error bar, 'cov', 'pt' = one value per point)
K = {'IMEP','IMEP [bar]','c'; 'COV','COV_{IMEP} [%]','cov'; 'Pmax','p_{max} [bar]','c'; 'CA50','CA50 [°aTDC]','c';
     'IgnDelay','Ignition delay [°CA]','c'; 'isfc','isfc [g/kWh]','c'; 'isNOx','isNO_x [g/kWh]','c';
     'isCO2e','isCO_2e [g/kWh]','c'; 'isHC','isHC [g/kWh]','c'; 'isSoot','isSoot [g/kWh]','c'; 'Lambda','\lambda [-]','pt'};
f = figure('Color','w','Position',[40 40 1450 920]);
tl = tiledlayout(f,3,4,'TileSpacing','compact','Padding','compact');
title(tl,'OME12.5: KPIs per test point','FontWeight','bold');
for k = 1:size(K,1)
    ax = nexttile(tl); hold(ax,'on'); h = gobjects(3,1);
    for L = 1:3
        R = D(L).R; c = S.load(L,:);
        switch K{k,3}
            case 'c',   [y, e] = ms_OME12_5(R, K{k,1});
            case 'cov', [m, sd] = ms_OME12_5(R, 'IMEP'); y = 100*sd./m; e = [];
            case 'pt',  y = [R.(K{k,1})]'; e = [];
        end
        h(L) = eb_OME12_5(ax, D(L).soi, y, e, c, S.mk{L});
    end
    xlim(ax,[11.5 21.5]); xticks(ax,12:21); ylabel(ax, K{k,2});
    if k >= 8, xlabel(ax,'SOI [°bTDC]'); end
end
lg = legend(ax, h, {D.label}, 'FontSize', 11); lg.Layout.Tile = 12;
save_fig_OME12_5(f, figDir, 'E_KPI_overview');
