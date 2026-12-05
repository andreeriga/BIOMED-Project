function [sbp_delayed, ibi_aligned] = delayCompensation(sbp, ibi, delay)
%Il delay deve essere non negativo, intero, minore della lunghezza di sbp/ibi
sbp_delayed = sbp(1:end-delay);
ibi_aligned = ibi(delay+1:end);
end