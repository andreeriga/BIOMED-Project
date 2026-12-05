% Test di sequenceDetection
% Parametri globali, da paper
sbp_threshold = 1;
ibi_threshold = 4;
min_length = 3;

%% Sequenza positiva
sbp = [100 102 104 106];
ibi = [800 820 840 860];

[positive_sequences, negative_sequences] = ...
    sequenceDetection(sbp, ibi, sbp_threshold, ibi_threshold, min_length);

assert(isequal(positive_sequences, [1 4 4]), 'Test 1: positive fallito');
assert(isempty(negative_sequences), 'Test 1: negative fallito');

%% Sequenza negativa
sbp = [108 106 104 102];
ibi = [850 830 810 790];

[positive_sequences, negative_sequences] = ...
    sequenceDetection(sbp, ibi, sbp_threshold, ibi_threshold, min_length);

assert(isempty(positive_sequences), 'Test 2: positive fallito');
assert(isequal(negative_sequences, [1 4 4]), 'Test 2: negative fallito');

%% Sequenza di due battiti non valida (< 3)
sbp = [108 106];
ibi = [850 830];

[positive_sequences, negative_sequences] = ...
    sequenceDetection(sbp, ibi, sbp_threshold, ibi_threshold, min_length);

assert(isempty(positive_sequences), 'Test 3: positive fallito');
assert(isempty(negative_sequences), 'Test 3: negative fallito');

%% Sequenza di esattamente 3 battiti
sbp = [108 106 104];
ibi = [850 830 810];

[positive_sequences, negative_sequences] = ...
    sequenceDetection(sbp, ibi, sbp_threshold, ibi_threshold, min_length);

assert(isempty(positive_sequences), 'Test 4: positive fallito');
assert(isequal(negative_sequences, [1 3 3]), 'Test 4: negative fallito');

%% Sequenze di piu' di 3 battiti
sbp = [100 102 104 106 108 106 104 102];
ibi = [800 820 840 860 850 830 810 790];

[positive_sequences, negative_sequences] = ...
    sequenceDetection(sbp, ibi, sbp_threshold, ibi_threshold, min_length);

assert(isequal(positive_sequences, [1 4 4]), 'Test 5: positive fallito');
assert(isequal(negative_sequences, [5 8 4]), 'Test 5: negative fallito');

%% Variazione SBP inferiore alla soglia
sbp = [100 102 104 104.5 106.5 108.5];
ibi = [800 820 840 860 880 900];

[positive_sequences, negative_sequences] = ...
    sequenceDetection(sbp, ibi, sbp_threshold, ibi_threshold, min_length);

assert(isequal(positive_sequences, [1 3 3; 4 6 3]), 'Test 6: positive fallito');
assert(isempty(negative_sequences), 'Test 6: negative fallito');

%% Variazione IBI inferiore alla soglia
sbp = [100 102 104 106 108 110];
ibi = [800 820 840 842 862 882];

[positive_sequences, negative_sequences] = ...
    sequenceDetection(sbp, ibi, sbp_threshold, ibi_threshold, min_length);

assert(isequal(positive_sequences, [1 3 3; 4 6 3]), 'Test 7: positive fallito');
assert(isempty(negative_sequences), 'Test 7: negative fallito');

%% Variazioni esattamente sulle soglie
sbp = [100 101 102 101 100];
ibi = [800 804 808 804 800];

[positive_sequences, negative_sequences] = ...
    sequenceDetection(sbp, ibi, sbp_threshold, ibi_threshold, min_length);

assert(isequal(positive_sequences, [1 3 3]), 'Test 8: positive fallito');
assert(isequal(negative_sequences, [3 5 3]), 'Test 8: negative fallito');

%% Segnali costanti
sbp = [100 100 100 100 100];
ibi = [800 800 800 800 800];

[positive_sequences, negative_sequences] = ...
    sequenceDetection(sbp, ibi, sbp_threshold, ibi_threshold, min_length);

assert(isempty(positive_sequences), 'Test 9: positive fallito');
assert(isempty(negative_sequences), 'Test 9: negative fallito');

%% Segnali discordanti
sbp = [100 102 104 106 108];
ibi = [880 860 840 820 800];

[positive_sequences, negative_sequences] = ...
    sequenceDetection(sbp, ibi, sbp_threshold, ibi_threshold, min_length);

assert(isempty(positive_sequences), 'Test 10: positive fallito');
assert(isempty(negative_sequences), 'Test 10: negative fallito');

%% Sequenza all'inizio del vettore
sbp = [100 102 104 104 104];
ibi = [800 820 840 840 840];

[positive_sequences, negative_sequences] = ...
    sequenceDetection(sbp, ibi, sbp_threshold, ibi_threshold, min_length);

assert(isequal(positive_sequences, [1 3 3]), 'Test 11: positive fallito');
assert(isempty(negative_sequences), 'Test 11: negative fallito');

%% Sequenza alla fine del vettore
sbp = [100 100 100 102 104];
ibi = [800 800 800 820 840];

[positive_sequences, negative_sequences] = ...
    sequenceDetection(sbp, ibi, sbp_threshold, ibi_threshold, min_length);

assert(isequal(positive_sequences, [3 5 3]), 'Test 12: positive fallito');
assert(isempty(negative_sequences), 'Test 12: negative fallito');

%% Presenza di piu' sequenze positive e negative
sbp = [100 102 104 104 106 108 108 106 104 104 102 100];
ibi = [800 820 840 840 860 880 880 860 840 840 820 800];

[positive_sequences, negative_sequences] = ...
    sequenceDetection(sbp, ibi, sbp_threshold, ibi_threshold, min_length);

assert(isequal(positive_sequences, [1 3 3; 4 6 3]), 'Test 13: positive fallito');
assert(isequal(negative_sequences, [7 9 3; 10 12 3]), 'Test 13: negative fallito');

%% Cambio diretto di segno
sbp = [100 102 104 106 104 102 100];
ibi = [800 820 840 860 840 820 800];

[positive_sequences, negative_sequences] = ...
    sequenceDetection(sbp, ibi, sbp_threshold, ibi_threshold, min_length);

assert(isequal(positive_sequences, [1 4 4]), 'Test 14: positive fallito');
assert(isequal(negative_sequences, [4 7 4]), 'Test 14: negative fallito');

%%
disp('Tutti i 14 test di sequenceDetection sono stati superati!');