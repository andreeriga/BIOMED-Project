% Test di sequenceRegression
tol = 1e-10;

%% Sequenza positiva perfettamente lineare
sbp = [100 102 104 106];
ibi = [800 820 840 860];
sequences = [1 4 4];

[brs, mean_error, slopes, errors] = ...
    sequenceRegression(sbp, ibi, sequences);

assert(abs(brs - 10) < tol, 'Test 1: brs fallito');
assert(abs(mean_error) < tol, 'Test 1: mean_error fallito');
assert(abs(slopes - 10) < tol, 'Test 1: slopes fallito');
assert(abs(errors) < tol, 'Test 1: errors fallito');

%% Sequenza negativa perfettamente lineare
sbp = [108 106 104 102];
ibi = [850 830 810 790];
sequences = [1 4 4];

[brs, mean_error, slopes, errors] = ...
    sequenceRegression(sbp, ibi, sequences);

assert(abs(brs - 10) < tol, 'Test 2: brs fallito');
assert(abs(mean_error) < tol, 'Test 2: mean_error fallito');
assert(abs(slopes - 10) < tol, 'Test 2: slopes fallito');
assert(abs(errors) < tol, 'Test 2: errors fallito');

%% Sequenza non perfettamente lineare
sbp = [100 102 104 106];
ibi = [800 824 844 860];
sequences = [1 4 4];

expected_error = sqrt(16 / (20 * (4 - 2)));

[brs, mean_error, slopes, errors] = ...
    sequenceRegression(sbp, ibi, sequences);

assert(abs(brs - 10) < tol, 'Test 3: brs fallito');
assert(abs(mean_error - expected_error) < tol, 'Test 3: mean_error fallito');
assert(abs(slopes - 10) < tol, 'Test 3: slopes fallito');
assert(abs(errors - expected_error) < tol, 'Test 3: errors fallito');

%% Sequenza di esattamente 3 battiti
sbp = [100 102 104];
ibi = [801 818 841];
sequences = [1 3 3];

expected_error = sqrt(6 / (8 * (3 - 2)));

[brs, mean_error, slopes, errors] = ...
    sequenceRegression(sbp, ibi, sequences);

assert(abs(brs - 10) < tol, 'Test 4: brs fallito');
assert(abs(mean_error - expected_error) < tol, 'Test 4: mean_error fallito');
assert(abs(slopes - 10) < tol, 'Test 4: slopes fallito');
assert(abs(errors - expected_error) < tol, 'Test 4: errors fallito');

%% Piu' sequenze con pendenze differenti
sbp = [100 102 104 106 110 112 114 116];
ibi = [800 824 844 860 899 941 981 1019];
sequences = [1 4 4; 5 8 4];

expected_slopes = [10; 20];

expected_errors = [
    sqrt(16 / (20 * (4 - 2)));
    sqrt(4 / (20 * (4 - 2)))
];

[brs, mean_error, slopes, errors] = ...
    sequenceRegression(sbp, ibi, sequences);

assert(abs(brs - 15) < tol, 'Test 5: brs fallito');
assert(abs(mean_error - mean(expected_errors)) < tol, 'Test 5: mean_error fallito');

assert(isequal(size(slopes), size(expected_slopes)) && ...
    all(abs(slopes - expected_slopes) < tol), 'Test 5: slopes fallito');

assert(isequal(size(errors), size(expected_errors)) && ...
    all(abs(errors - expected_errors) < tol), 'Test 5: errors fallito');

%% Sequenze con lunghezze differenti
sbp = [100 102 104 110 112 114 116 118];
ibi = [800 812 824 901 927 956 983 1013];
sequences = [1 3 3; 4 8 5];

expected_slopes = [6; 14];

expected_errors = [
    0;
    sqrt(4 / (40 * (5 - 2)))
];

[brs, mean_error, slopes, errors] = ...
    sequenceRegression(sbp, ibi, sequences);

assert(abs(brs - 10) < tol, 'Test 6: brs fallito');
assert(abs(mean_error - mean(expected_errors)) < tol, 'Test 6: mean_error fallito');

assert(isequal(size(slopes), size(expected_slopes)) && ...
    all(abs(slopes - expected_slopes) < tol), 'Test 6: slopes fallito');

assert(isequal(size(errors), size(expected_errors)) && ...
    all(abs(errors - expected_errors) < tol), 'Test 6: errors fallito');

%% Sequenza interna al vettore
sbp = [120 115 100 102 104 106 130 140];
ibi = [900 880 800 824 844 860 950 980];
sequences = [3 6 4];

expected_error = sqrt(16 / (20 * (4 - 2)));

[brs, mean_error, slopes, errors] = ...
    sequenceRegression(sbp, ibi, sequences);

assert(abs(brs - 10) < tol, 'Test 7: brs fallito');
assert(abs(mean_error - expected_error) < tol, 'Test 7: mean_error fallito');
assert(abs(slopes - 10) < tol, 'Test 7: slopes fallito');
assert(abs(errors - expected_error) < tol, 'Test 7: errors fallito');

%% Nessuna sequenza valida
sbp = [100 100 100 100];
ibi = [800 800 800 800];
sequences = zeros(0, 3);

[brs, mean_error, slopes, errors] = ...
    sequenceRegression(sbp, ibi, sequences);

assert(isnan(brs), 'Test 8: brs fallito');
assert(isnan(mean_error), 'Test 8: mean_error fallito');
assert(isempty(slopes), 'Test 8: slopes fallito');
assert(isempty(errors), 'Test 8: errors fallito');

%% 
disp('Tutti gli 8 test di sequenceDetection sono stati superati!');
