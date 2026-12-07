function [results, histories, best_time, best_delay] = ...
    optimalRecordingTimeAnalysis(sbp, ibi, ...
    sbp_threshold, ibi_threshold, min_length, ...
    fc, max_delay, min_time, tolerance_time)

[sbp_filtered, ibi_filtered, ~, ~] = ...
    movingAverageFilter(sbp, ibi, fc);

reference_results = delayedSequenceMethod( ...
    sbp_filtered, ibi_filtered, sbp_threshold, ...
    ibi_threshold, min_length, 0);

positive_ref_error = reference_results(1,4);
negative_ref_error = reference_results(1,5);

results = NaN(max_delay+1, 5);
histories = cell(max_delay+1, 1);

for delay = 0:max_delay

    ii = delay + 1;

    [t_opt, history, t_paper] = optimalRecordingTime( ...
        sbp, ibi, sbp_threshold, ibi_threshold, ...
        min_length, fc, delay, positive_ref_error, ...
        negative_ref_error, min_time, tolerance_time);

    histories{ii} = history;

    num_iterations = size(history, 1);
    accepted_count = sum(history(:,7));

    results(ii,:) = [delay, t_opt, t_paper, ...
        num_iterations, accepted_count];

end

if all(isnan(results(:,2)))
    best_time = NaN;
    best_delay = NaN;
else
    [best_time, idx] = min(results(:,2), [], 'omitnan');
    best_delay = results(idx,1);

end
end