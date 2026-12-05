function [brs, mean_error, slopes, errors] = sequenceRegression(sbp, ibi, sequences)
sequences_number = size(sequences, 1);
slopes = zeros(sequences_number, 1);
errors = zeros(sequences_number, 1);

for ii = 1:sequences_number
    row = sequences(ii, :);
    start_idx = row(1);
    end_idx = row(2);
    sbp_sequence = sbp(start_idx:end_idx);
    ibi_sequence = ibi(start_idx:end_idx);

    p = polyfit(sbp_sequence, ibi_sequence, 1);
    slopes(ii) = p(1);
    ibi_hat = polyval(p, sbp_sequence);
    
    sse = sum((ibi_sequence - ibi_hat).^2);
    sxx = sum((sbp_sequence-mean(sbp_sequence)).^2);
    np = length(ibi_sequence);

    errors(ii) = sqrt(sse / (sxx * (np - 2)));
end

brs = mean(slopes);
mean_error = mean(errors);

end
