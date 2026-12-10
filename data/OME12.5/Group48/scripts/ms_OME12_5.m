function [m, sd] = ms_OME12_5(R, f)
%MS_OME12_5 Mean and std over the cycles of per-cycle field f, one value per test point (column vectors).
m  = arrayfun(@(r) mean(R(r).(f),'omitnan'), 1:numel(R))';
sd = arrayfun(@(r) std(R(r).(f),'omitnan'),  1:numel(R))';
end
