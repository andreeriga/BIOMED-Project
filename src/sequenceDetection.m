function [positive_sequences, negative_sequences] = sequenceDetection(sbp, ibi, sbp_threshold, ibi_threshold, min_length)

% Calcolo delle variazioni
delta_sbp = diff(sbp);
delta_ibi = diff(ibi);

% Classificazione delle variazioni
% Verranno classificate come +1(le positive), 0(le non valide) e -1(le negative)
classif = zeros(1, length(delta_sbp));

for ii = 1:length(delta_sbp)
    if delta_ibi(ii) >= ibi_threshold && delta_sbp(ii) >= sbp_threshold
        classif(ii) = 1;
    elseif delta_ibi(ii) <= -ibi_threshold && delta_sbp(ii) <= -sbp_threshold
        classif(ii) = -1;
    else
        classif(ii) = 0;
    end
end

% STEP 3 - Inizializzazione
positive_sequences = zeros(0, 3);
negative_sequences = zeros(0, 3);

current_type = 0;
start_idx = 0;
counter = 0;

% Aggiunta di uno zero per chiudere l'ultimo gruppo
classif = [classif, 0];

% Individuazione delle sequenze
for ii = 1:length(classif)

    if classif(ii) == current_type
        if current_type ~= 0
            counter = counter + 1;
        end
    else
        if current_type ~= 0 && counter + 1 >= min_length
            end_idx = ii;
            sequence_length = counter + 1;

            if current_type == 1
                positive_sequences(end+1, :) = ...
                    [start_idx, end_idx, sequence_length];

            elseif current_type == -1
                negative_sequences(end+1, :) = ...
                    [start_idx, end_idx, sequence_length];
            end
        end
        current_type = classif(ii);

        if current_type ~= 0
            start_idx = ii;
            counter = 1;
        else
            start_idx = 0;
            counter = 0;
        end
    end
end
end