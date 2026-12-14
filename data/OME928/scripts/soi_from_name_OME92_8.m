function soi = soi_from_name_OME92_8(names)
%SOI_FROM_NAME_OME92_8 Commanded SOI [deg bTDC] from OME92/8 file names.
% Handles '..._1barSOI14_fdaq.txt', '..._4.5bar928SOI14_fdaq.txt' and '..._OME928-3-bar 14SOI_fdaq.txt'.
if ischar(names), names = {names}; end
soi = nan(1, numel(names));
for k = 1:numel(names)
    t = regexp(names{k}, 'SOI(\d+)_[fs]daq', 'tokens', 'once');
    if isempty(t), t = regexp(names{k}, '(\d+)SOI_[fs]daq', 'tokens', 'once'); end
    soi(k) = str2double(t{1});
end
end
