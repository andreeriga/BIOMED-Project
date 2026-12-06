function [sbp_filtered, ibi_filtered, M, fs_beat] = movingAverageFilter(sbp, ibi, fc)
% fc rappresenta la frequenza di taglio, nel paper è 0,15Hz
fs_beat = 1000 / mean(ibi);
M = round(fs_beat/fc);
h = ones(1,M)/M;
sbp_filtered = conv(sbp,h,'valid');
ibi_filtered = conv(ibi,h,'valid');
end