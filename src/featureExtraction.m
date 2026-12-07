function [sbp, ibi] = featureExtraction(bp, peak_idx, fs)
sbp = bp(peak_idx(2:end));
ibi = 1000 * diff(peak_idx) / fs;
% Solo per compatibilità con le altre funzioni sviluppate
% restituiamo due vettori riga
sbp = sbp(:)';
ibi = ibi(:)';
end