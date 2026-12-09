function S = style_OME92_8(fs)
%STYLE_OME92_8 Colours, markers and axes defaults (same palette as the OME12.5 figures).
if nargin < 1, fs = 12; end
S.blue=[15 77 146]/255; S.blue2=[55 117 186]/255; S.red=[182 67 66]/255; S.teal=[66 148 158]/255;
S.violet=[154 77 142]/255; S.grey=[207 206 206]/255;
S.load = [S.blue; S.red; S.teal]; S.mk = {'o','s','^'};
set(groot,'defaultAxesFontName','Arial','defaultAxesFontSize',fs,'defaultAxesLineWidth',1.4, ...
    'defaultAxesTickDir','out','defaultAxesBox','off','defaultLineLineWidth',1.8,'defaultLegendBox','off');
end
