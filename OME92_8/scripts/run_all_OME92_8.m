%% Run the full OME92/8 post-processing: results CSV + all figures in ../figures
% (each script starts with "clear", so they are called by name from this folder)
cd(fileparts(mfilename('fullpath')));
injection_sweep_OME92_8;   % results CSV + A, C, D
kpi_cycles_OME92_8;        % F1, F2, F4
kpi_overview_OME92_8;      % E
final_figures_OME92_8;     % 1, 2, 2b, 3-6
disp('OME92_8: all figures written to ../figures');
