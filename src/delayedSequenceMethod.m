function results = delayedSequenceMethod(sbp, ibi, sbp_threshold, ibi_threshold, min_length, max_delay)
results = zeros(max_delay+1,9);

for delay = 0:max_delay
    ii = delay+1;
    [sbp_delayed, ibi_aligned] = delayCompensation(sbp, ibi,delay);
    
    [positive_sequences, negative_sequences] = sequenceDetection(sbp_delayed, ibi_aligned, sbp_threshold, ibi_threshold, min_length);
    
    [positive_brs, positive_mean_error, ~, ~] = ...
        sequenceRegression(sbp_delayed, ibi_aligned, positive_sequences);
    
    [negative_brs, negative_mean_error, ~, ~] = ...
        sequenceRegression(sbp_delayed, ibi_aligned, negative_sequences);
    
    results(ii,:) = [delay, positive_brs, negative_brs, positive_mean_error, negative_mean_error, ...
        size(positive_sequences, 1), size(negative_sequences, 1), ...
        sum(positive_sequences(:, 3)), sum(negative_sequences(:, 3))];
end
end