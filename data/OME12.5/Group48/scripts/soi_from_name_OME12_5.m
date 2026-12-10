function soi = soi_from_name_OME12_5(names)
%SOI_FROM_NAME_OME12_5 Commanded SOI [deg bTDC] from OME12.5 file names, e.g. '..._Imep3.0_btdc_14_fdaq.txt'.
if ischar(names), names = {names}; end
soi = nan(1, numel(names));
for k = 1:numel(names)
    t = regexp(names{k}, 'btdc_(\d+)_[fs]daq', 'tokens', 'once');
    soi(k) = str2double(t{1});
end
end
