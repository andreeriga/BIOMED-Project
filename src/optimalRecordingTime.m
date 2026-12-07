function [t_opt, history, t_paper] = optimalRecordingTime( ...
    sbp, ibi, sbp_threshold, ibi_threshold, min_length, ...
    fc, delay, ref_error_pos, ref_error_neg, min_time, tolerance_time)

    t = cumsum(ibi) / 1000;
    N = length(sbp);

    test_end = N;
    complement_end = N;
    best_end = NaN;

    history = zeros(0, 7);
    iteration = 0;

    t_opt = NaN;
    t_paper = NaN;

    split_test = true;
    final_check = false;

    if any(isnan([ref_error_pos, ref_error_neg])) || ...
       any(isinf([ref_error_pos, ref_error_neg]))
        return;
    end

    while true

        if split_test

            half_idx = floor(test_end / 2);

            if half_idx == 0 || t(half_idx) < min_time
                break;
            end

            complement_end = test_end;
            test_end = half_idx;

        end

        sbp_test = sbp(1:test_end);
        ibi_test = ibi(1:test_end);

        test_time = t(test_end);
        complement_time = t(complement_end) - t(test_end);

        test_error_pos = NaN;
        test_error_neg = NaN;

        M_test = round((1000 / mean(ibi_test)) / fc);

        if M_test >= 1 && ...
           test_end - M_test + 1 >= delay + min_length

            [sbp_filtered, ibi_filtered, ~, ~] = ...
                movingAverageFilter(sbp_test, ibi_test, fc);

            [sbp_delayed, ibi_aligned] = ...
                delayCompensation(sbp_filtered, ibi_filtered, delay);

            [positive_sequences, negative_sequences] = ...
                sequenceDetection(sbp_delayed, ibi_aligned, ...
                sbp_threshold, ibi_threshold, min_length);

            [~, test_error_pos, ~, ~] = ...
                sequenceRegression(sbp_delayed, ibi_aligned, ...
                positive_sequences);

            [~, test_error_neg, ~, ~] = ...
                sequenceRegression(sbp_delayed, ibi_aligned, ...
                negative_sequences);

        end

        accepted = test_error_pos < ref_error_pos && ...
                   test_error_neg < ref_error_neg;

        iteration = iteration + 1;

        history(end+1, :) = [iteration, test_end, ...
            test_time, complement_time, ...
            test_error_pos, test_error_neg, accepted];

        if accepted

            if isnan(best_end) || test_end < best_end
                best_end = test_end;
            end

        end

        if final_check
            break;
        end

        if accepted

            split_test = true;

        else

            complement_length = complement_end - test_end;
            half_complement = floor(complement_length / 2);

            if half_complement == 0
                break;
            end

            test_end = test_end + half_complement;

            complement_time = t(complement_end) - t(test_end);

            split_test = false;

            if complement_time <= tolerance_time
                final_check = true;
            end

        end

    end

    t_paper = t(test_end);

    if ~isnan(best_end)
        t_opt = t(best_end);
    end

end