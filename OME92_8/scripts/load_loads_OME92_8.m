function D = load_loads_OME92_8(here)
%LOAD_LOADS_OME92_8 Per-cycle data of all three loads. Label = aimed IMEP ± largest deviation (rounded up to 0.1 bar).
folders = {'1 bar','3 bar','4.5 bar'};      % LabVIEW data folders
emis    = {'1','3','4.5'};                  % emissions_OME92-8_IMEP<x>.csv
aim     = [1.5 3 4.5];                      % aimed IMEP [bar]
D = struct();
for L = 1:3
    [R, soi] = kpi_cycle_data_OME92_8(fullfile(here,'..','raw_data',folders{L}), ...
                                      fullfile(here,'..','data',['emissions_OME92-8_IMEP' emis{L} '.csv']));
    imep = arrayfun(@(r) mean(R(r).IMEP), 1:numel(R));
    pm = max(0.1, ceil(round(max(abs(imep - aim(L)))*10, 6))/10);
    D(L).aim = aim(L); D(L).folder = folders{L}; D(L).R = R; D(L).soi = soi(:);
    D(L).label = sprintf('IMEP %g ± %.1f bar', aim(L), pm);
end
end
