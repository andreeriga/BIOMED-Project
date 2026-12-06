% Test di movingAverageFilter
fc = 0.15;
tol = 1e-10;

%% Calcolo della frequenza media di campionamento
sbp = 100 * ones(1,10);
ibi = [700 900 700 900 700 900 700 900 700 900];

[~, ~, ~, fs_beat] = ...
    movingAverageFilter(sbp, ibi, fc);

assert(abs(fs_beat - 1.25) < tol, 'Test 1: fs_beat fallito');

%% Dimensionamento e arrotondamento della finestra
sbp = 100 * ones(1,20);
ibi = 800 * ones(1,20);

[~, ~, M, ~] = ...
    movingAverageFilter(sbp, ibi, fc);

assert(M == 8, 'Test 2: arrotondamento per difetto fallito');

ibi = 750 * ones(1,20);

[~, ~, M, ~] = ...
    movingAverageFilter(sbp, ibi, fc);

assert(M == 9, 'Test 2: arrotondamento per eccesso fallito');

%% Segnali costanti
sbp = 100 * ones(1,12);
ibi = 800 * ones(1,12);

[sbp_filtered, ibi_filtered, ~, ~] = ...
    movingAverageFilter(sbp, ibi, fc);

assert(all(abs(sbp_filtered - 100) < tol), 'Test 3: sbp fallito');
assert(all(abs(ibi_filtered - 800) < tol), 'Test 3: ibi fallito');

%% Segnali linearmente crescenti
sbp = [100 101 102 103 104 105 106 107 108 109];
ibi = [782 786 790 794 798 802 806 810 814 818];

[sbp_filtered, ibi_filtered, ~, ~] = ...
    movingAverageFilter(sbp, ibi, fc);

expected_sbp = [103.5 104.5 105.5];
expected_ibi = [796 800 804];

assert(all(abs(sbp_filtered - expected_sbp) < tol), 'Test 4: sbp fallito');
assert(all(abs(ibi_filtered - expected_ibi) < tol), 'Test 4: ibi fallito');

%% Segnali linearmente decrescenti
sbp = [109 108 107 106 105 104 103 102 101 100];
ibi = [818 814 810 806 802 798 794 790 786 782];

[sbp_filtered, ibi_filtered, ~, ~] = ...
    movingAverageFilter(sbp, ibi, fc);

expected_sbp = [105.5 104.5 103.5];
expected_ibi = [804 800 796];

assert(all(abs(sbp_filtered - expected_sbp) < tol), 'Test 5: sbp fallito');
assert(all(abs(ibi_filtered - expected_ibi) < tol), 'Test 5: ibi fallito');

%% Lunghezza dei vettori filtrati
sbp = 100 * ones(1,20);
ibi = 800 * ones(1,20);

[sbp_filtered, ibi_filtered, M, ~] = ...
    movingAverageFilter(sbp, ibi, fc);

assert(length(sbp_filtered) == length(sbp)-M+1, ...
    'Test 6: lunghezza sbp fallita');

assert(length(ibi_filtered) == length(ibi)-M+1, ...
    'Test 6: lunghezza ibi fallita');

%% Finestra di lunghezza M = 1
sbp = [100 102 104 106 108];
ibi = [780 790 800 810 820];

fc_test = 1.25;

[sbp_filtered, ibi_filtered, M, ~] = ...
    movingAverageFilter(sbp, ibi, fc_test);

assert(M == 1, 'Test 7: M fallito');
assert(isequal(sbp_filtered, sbp), 'Test 7: sbp fallito');
assert(isequal(ibi_filtered, ibi), 'Test 7: ibi fallito');

%% Finestra di lunghezza M = N
sbp = [100 102 104 106 108 110 112 114];
ibi = [786 790 794 798 802 806 810 814];

[sbp_filtered, ibi_filtered, M, ~] = ...
    movingAverageFilter(sbp, ibi, fc);

assert(M == length(sbp), 'Test 8: M fallito');

assert(isscalar(sbp_filtered), 'Test 8: dimensione sbp fallita');
assert(isscalar(ibi_filtered), 'Test 8: dimensione ibi fallita');

assert(abs(sbp_filtered - 107) < tol, 'Test 8: sbp fallito');
assert(abs(ibi_filtered - 800) < tol, 'Test 8: ibi fallito');

%% Risposta impulsiva
sbp = zeros(1,25);
sbp(12) = 1;
ibi = 800 * ones(1,25);

[sbp_filtered, ~, M, ~] = ...
    movingAverageFilter(sbp, ibi, fc);

expected_sbp = zeros(1,18);
expected_sbp(5:12) = 0.125;

assert(M == 8, 'Test 9: M fallito');
assert(all(abs(sbp_filtered - expected_sbp) < tol), ...
    'Test 9: risposta impulsiva fallita');

assert(abs(sum(sbp_filtered) - 1) < tol, ...
    'Test 9: normalizzazione fallita');

%% Sinusoide a bassa frequenza
N = 100;
n = 0:N-1;
fs_expected = 1.25;
f = 0.05;

sbp = 100 + 10*sin(2*pi*f*n/fs_expected);
ibi = 800 * ones(1,N);

[sbp_filtered, ~, ~, ~] = ...
    movingAverageFilter(sbp, ibi, fc);

gain = sin(pi*8*f/fs_expected) / ...
    (8*sin(pi*f/fs_expected));

n_filtered = (0:N-8) + 3.5;

expected_sbp = 100 + ...
    10*gain*sin(2*pi*f*n_filtered/fs_expected);

assert(all(abs(sbp_filtered - expected_sbp) < tol), ...
    'Test 10: risposta a bassa frequenza fallita');

%% Sinusoide alla frequenza del primo zero
N = 100;
n = 0:N-1;
fs_expected = 1.25;
f = 0.15625;

sbp = 100 + 10*sin(2*pi*f*n/fs_expected);
ibi = 800 * ones(1,N);

[sbp_filtered, ~, ~, ~] = ...
    movingAverageFilter(sbp, ibi, fc);

assert(all(abs(sbp_filtered - 100) < tol), ...
    'Test 11: annullamento della sinusoide fallito');

%% Sinusoide alla frequenza nominale di taglio (0.15 Hz)
N = 100;
n = 0:N-1;
fs_expected = 1.25;
f = 0.15;

sbp = 100 + 10*sin(2*pi*f*n/fs_expected);
ibi = 800 * ones(1,N);

[sbp_filtered, ~, ~, ~] = ...
    movingAverageFilter(sbp, ibi, fc);

gain = sin(pi*8*f/fs_expected) / ...
    (8*sin(pi*f/fs_expected));

n_filtered = (0:N-8) + 3.5;

expected_sbp = 100 + ...
    10*gain*sin(2*pi*f*n_filtered/fs_expected);

assert(all(abs(sbp_filtered - expected_sbp) < tol), ...
    'Test 12: risposta a 0.15 Hz fallita');

%% Confronto con movmean
sbp = [100 103 105 101 108 110 106 104 102 107 109 105];
ibi = [780 790 800 810 820 800 790 810 820 780 800 800];

[sbp_filtered, ibi_filtered, M, ~] = ...
    movingAverageFilter(sbp, ibi, fc);

expected_sbp = movmean(sbp, M, 'Endpoints', 'discard');
expected_ibi = movmean(ibi, M, 'Endpoints', 'discard');

assert(isequal(size(sbp_filtered), size(expected_sbp)), ...
    'Test 13: dimensione sbp fallita');

assert(isequal(size(ibi_filtered), size(expected_ibi)), ...
    'Test 13: dimensione ibi fallita');

assert(all(abs(sbp_filtered - expected_sbp) < tol), ...
    'Test 13: sbp fallito');

assert(all(abs(ibi_filtered - expected_ibi) < tol), ...
    'Test 13: ibi fallito');

%% Conservazione del ritardo relativo
N = 80;
n = 0:N-1;
delay = 2;
brs_true = 10;

sbp = 100 + 5*sin(2*pi*n/20) + 2*cos(2*pi*n/10);

ibi = 800 + brs_true * ...
    (5*sin(2*pi*(n-delay)/20) + 2*cos(2*pi*(n-delay)/10));

[sbp_filtered, ibi_filtered, M, fs_beat] = ...
    movingAverageFilter(sbp, ibi, fc);

expected_ibi = 800 + brs_true*(sbp_filtered(1:end-delay)-100);

assert(all(abs(ibi_filtered(delay+1:end) - expected_ibi) < tol), ...
    'Test 14: conservazione del ritardo relativo fallita');

%%
disp('Tutti i 14 test di movingAverageFilter sono stati superati!');