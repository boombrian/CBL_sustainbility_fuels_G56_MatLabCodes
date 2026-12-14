%% Run the full OME12.5 post-processing: results CSV + all figures in ../figures
% (each script starts with "clear", so they are called by name from this folder)
cd(fileparts(mfilename('fullpath')));
injection_sweep_OME12_5;   % results CSV + A, C, D
kpi_cycles_OME12_5;        % F1, F2, F4
kpi_overview_OME12_5;      % E
final_figures_OME12_5;     % 1, 2, 2b, 3-6
disp('OME12_5: all figures written to ../figures');
