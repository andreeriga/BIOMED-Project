function [peak_idx, detection_signal, candidate_idx] = ...
    peakDetection(bp, fs, threshold, min_distance_time, ...
    search_time, smooth_samples)
bp_smooth = movmean(bp, smooth_samples);

bp_derivative = zeros(size(bp));
bp_derivative(2:end-1) = diff(bp_smooth, 2) * fs^2;

detection_signal = max(0,-bp_derivative);

min_distance = ceil(min_distance_time * fs);
[~, candidate_idx] = findpeaks(detection_signal, ...
    'MinPeakHeight', threshold, ...
    'MinPeakDistance', min_distance);

search_samples = round(search_time * fs);
peak_idx = zeros(size(candidate_idx));

for ii = 1:length(candidate_idx)
    % Per non uscire dai limiti del vettore
    start_idx = max(1, candidate_idx(ii) - search_samples);
    end_idx = min(length(bp), candidate_idx(ii) + search_samples);
    [~, local_idx] = max(bp(start_idx:end_idx));
    peak_idx(ii) = local_idx + start_idx - 1;
end
peak_idx = unique(peak_idx);

ii = 1;
while ii < length(peak_idx)
    distance = peak_idx(ii+1) - peak_idx(ii);
    if distance < min_distance
        if bp(peak_idx(ii)) >= bp(peak_idx(ii+1))
            peak_idx(ii+1) = [];
        else
            peak_idx(ii) = [];
            ii = max(1, ii-1);
        end
    else
        ii = ii + 1;
    end
end

end