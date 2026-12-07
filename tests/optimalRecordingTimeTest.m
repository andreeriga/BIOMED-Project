% Test di optimalRecordingTime
sbp_threshold = 1;
ibi_threshold = 4;
min_length = 3;

fc = 0.15;
fc_test = 1;

min_time = 180;
tolerance_time = 10;
tol = 1e-10;

sbp_block = [100 102 104 106 106 104 102 100];
ibi_clean = [970 990 1010 1030 1030 1010 990 970];
ibi_noisy = ibi_clean + [2 -2 -2 2 2 -2 -2 2];

%% Tutti i segmenti accettati
sbp = repmat(sbp_block, 1, 112);
ibi = repmat(ibi_noisy, 1, 112);

delay = 0;
ref_error_pos = 1;
ref_error_neg = 1;

[t_opt, history, t_paper] = optimalRecordingTime( ...
    sbp, ibi, sbp_threshold, ibi_threshold, min_length, ...
    fc_test, delay, ref_error_pos, ref_error_neg, ...
    min_time, tolerance_time);

assert(abs(t_opt - 224) < tol, 'Test 1: t_opt fallito');
assert(abs(t_paper - 224) < tol, 'Test 1: t_paper fallito');

assert(isequal(history(:,2), [448; 224]), ...
    'Test 1: partizionamento fallito');

assert(isequal(history(:,7), [1; 1]), ...
    'Test 1: accettazione fallita');

%% Tutti i segmenti rifiutati
sbp = repmat(sbp_block, 1, 112);
ibi = repmat(ibi_noisy, 1, 112);

delay = 0;
ref_error_pos = 0.1;
ref_error_neg = 0.1;

[t_opt, history, t_paper] = optimalRecordingTime( ...
    sbp, ibi, sbp_threshold, ibi_threshold, min_length, ...
    fc_test, delay, ref_error_pos, ref_error_neg, ...
    min_time, tolerance_time);

expected_indices = [448; 672; 784; 840; 868; 882; 889];

assert(isnan(t_opt), 'Test 2: t_opt fallito');

assert(abs(t_paper - 888.972) < tol, ...
    'Test 2: t_paper fallito');

assert(isequal(history(:,2), expected_indices), ...
    'Test 2: estensione fallita');

assert(all(history(:,7) == 0), ...
    'Test 2: rifiuto fallito');

assert(history(end,4) <= tolerance_time, ...
    'Test 2: arresto fallito');

%% Accettazione, rifiuto, accettazione
sbp = repmat(sbp_block, 1, 112);

ibi = [repmat(ibi_noisy, 1, 28), ...
       repmat(ibi_clean, 1, 84)];

delay = 0;
ref_error_pos = 0.5;
ref_error_neg = 0.5;

[t_opt, history, t_paper] = optimalRecordingTime( ...
    sbp, ibi, sbp_threshold, ibi_threshold, min_length, ...
    fc_test, delay, ref_error_pos, ref_error_neg, ...
    min_time, tolerance_time);

assert(abs(t_opt - 336) < tol, 'Test 3: t_opt fallito');
assert(abs(t_paper - 336) < tol, 'Test 3: t_paper fallito');

assert(isequal(history(:,2), [448; 224; 336]), ...
    'Test 3: partizionamento fallito');

assert(isequal(history(:,7), [1; 0; 1]), ...
    'Test 3: transizioni fallite');

%% Prima meta' esattamente di 180 secondi
sbp = repmat(sbp_block, 1, 45);
ibi = repmat(ibi_noisy, 1, 45);

delay = 0;
ref_error_pos = 1;
ref_error_neg = 1;

[t_opt, history, t_paper] = optimalRecordingTime( ...
    sbp, ibi, sbp_threshold, ibi_threshold, min_length, ...
    fc_test, delay, ref_error_pos, ref_error_neg, ...
    min_time, tolerance_time);

assert(abs(t_opt - 180) < tol, 'Test 4: t_opt fallito');
assert(abs(t_paper - 180) < tol, 'Test 4: t_paper fallito');

assert(size(history,1) == 1, ...
    'Test 4: numero di iterazioni fallito');

assert(history(1,7) == 1, ...
    'Test 4: accettazione fallita');

%% Prima meta' inferiore a 180 secondi
sbp = repmat(sbp_block, 1, 44);
ibi = repmat(ibi_noisy, 1, 44);

delay = 0;
ref_error_pos = 1;
ref_error_neg = 1;

[t_opt, history, t_paper] = optimalRecordingTime( ...
    sbp, ibi, sbp_threshold, ibi_threshold, min_length, ...
    fc_test, delay, ref_error_pos, ref_error_neg, ...
    min_time, tolerance_time);

assert(isnan(t_opt), 'Test 5: t_opt fallito');
assert(abs(t_paper - 352) < tol, 'Test 5: t_paper fallito');

assert(isempty(history), ...
    'Test 5: arresto prima del partizionamento fallito');

%% Complement esattamente di 10 secondi
sbp = 100 * ones(1,640);
ibi = 1000 * ones(1,640);

delay = 0;
ref_error_pos = 1;
ref_error_neg = 1;

[t_opt, history, t_paper] = optimalRecordingTime( ...
    sbp, ibi, sbp_threshold, ibi_threshold, min_length, ...
    fc_test, delay, ref_error_pos, ref_error_neg, ...
    min_time, tolerance_time);

expected_indices = [320; 480; 560; 600; 620; 630];

assert(isnan(t_opt), 'Test 6: t_opt fallito');
assert(abs(t_paper - 630) < tol, 'Test 6: t_paper fallito');

assert(isequal(history(:,2), expected_indices), ...
    'Test 6: partizionamento fallito');

assert(abs(history(end,4) - 10) < tol, ...
    'Test 6: condizione di arresto fallita');

%% Errore uguale al riferimento
sbp = repmat(sbp_block, 1, 112);
ibi = repmat(ibi_noisy, 1, 112);

delay = 0;

[sbp_filtered, ibi_filtered, ~, ~] = ...
    movingAverageFilter(sbp(1:448), ibi(1:448), fc_test);

reference_test = delayedSequenceMethod( ...
    sbp_filtered, ibi_filtered, sbp_threshold, ...
    ibi_threshold, min_length, 0);

ref_error_pos = reference_test(1,4);
ref_error_neg = reference_test(1,5) + 1;

[~, history, ~] = optimalRecordingTime( ...
    sbp, ibi, sbp_threshold, ibi_threshold, min_length, ...
    fc_test, delay, ref_error_pos, ref_error_neg, ...
    min_time, tolerance_time);

assert(history(1,5) == ref_error_pos, ...
    'Test 7: uguaglianza errore positivo fallita');

assert(history(1,6) < ref_error_neg, ...
    'Test 7: errore negativo fallito');

assert(history(1,7) == 0, ...
    'Test 7: disuguaglianza stretta fallita');

%% Errori di riferimento non validi
sbp = repmat(sbp_block, 1, 112);
ibi = repmat(ibi_noisy, 1, 112);

delay = 0;
ref_error_pos = NaN;
ref_error_neg = 1;

[t_opt, history, t_paper] = optimalRecordingTime( ...
    sbp, ibi, sbp_threshold, ibi_threshold, min_length, ...
    fc_test, delay, ref_error_pos, ref_error_neg, ...
    min_time, tolerance_time);

assert(isnan(t_opt), 'Test 8: gestione NaN fallita');
assert(isnan(t_paper), 'Test 8: t_paper con NaN fallito');
assert(isempty(history), 'Test 8: history con NaN fallito');

ref_error_pos = 1;
ref_error_neg = Inf;

[t_opt, history, t_paper] = optimalRecordingTime( ...
    sbp, ibi, sbp_threshold, ibi_threshold, min_length, ...
    fc_test, delay, ref_error_pos, ref_error_neg, ...
    min_time, tolerance_time);

assert(isnan(t_opt), 'Test 8: gestione Inf fallita');
assert(isnan(t_paper), 'Test 8: t_paper con Inf fallito');
assert(isempty(history), 'Test 8: history con Inf fallito');

%% Assenza di sequenze valide
sbp = 100 * ones(1,896);
ibi = 1000 * ones(1,896);

delay = 0;
ref_error_pos = 1;
ref_error_neg = 1;

[t_opt, history, ~] = optimalRecordingTime( ...
    sbp, ibi, sbp_threshold, ibi_threshold, min_length, ...
    fc_test, delay, ref_error_pos, ref_error_neg, ...
    min_time, tolerance_time);

assert(isnan(t_opt), 'Test 9: t_opt fallito');

assert(all(isnan(history(:,5))), ...
    'Test 9: errore positivo fallito');

assert(all(isnan(history(:,6))), ...
    'Test 9: errore negativo fallito');

assert(all(history(:,7) == 0), ...
    'Test 9: accettazione fallita');

%% Ultima verifica positiva
sbp = repmat(sbp_block, 1, 112);

ibi = [repmat(ibi_noisy, 1, 110), ...
       ibi_clean, ibi_noisy];

delay = 0;
ref_error_pos = 0.63;
ref_error_neg = 0.63;

[t_opt, history, t_paper] = optimalRecordingTime( ...
    sbp, ibi, sbp_threshold, ibi_threshold, min_length, ...
    fc_test, delay, ref_error_pos, ref_error_neg, ...
    min_time, tolerance_time);

assert(abs(t_opt - 888.972) < tol, ...
    'Test 10: t_opt fallito');

assert(abs(t_opt - t_paper) < tol, ...
    'Test 10: t_paper fallito');

assert(isequal(history(:,7), [0; 0; 0; 0; 0; 0; 1]), ...
    'Test 10: verifica finale fallita');

assert(history(end,4) <= tolerance_time, ...
    'Test 10: arresto fallito');

%% Ultima verifica negativa
sbp = repmat(sbp_block, 1, 112);

ibi = [repmat(ibi_noisy, 1, 55), ...
       ibi_clean, repmat(ibi_noisy, 1, 56)];

delay = 0;
ref_error_pos = 0.625;
ref_error_neg = 0.625;

[t_opt, history, t_paper] = optimalRecordingTime( ...
    sbp, ibi, sbp_threshold, ibi_threshold, min_length, ...
    fc_test, delay, ref_error_pos, ref_error_neg, ...
    min_time, tolerance_time);

assert(abs(t_opt - 448) < tol, ...
    'Test 11: conservazione best_end fallita');

assert(abs(t_paper - 440.97) < tol, ...
    'Test 11: t_paper fallito');

assert(isequal(history(:,7), [1; 0; 0; 0; 0; 0; 0]), ...
    'Test 11: verifica finale fallita');

assert(t_paper < t_opt, ...
    'Test 11: distinzione degli output fallita');

%% Durata con IBI variabili
sbp = 100 * ones(1,800);
ibi = [800 * ones(1,400), 1200 * ones(1,400)];

delay = 0;
ref_error_pos = 1;
ref_error_neg = 1;

[~, history, ~] = optimalRecordingTime( ...
    sbp, ibi, sbp_threshold, ibi_threshold, min_length, ...
    fc_test, delay, ref_error_pos, ref_error_neg, ...
    min_time, tolerance_time);

assert(isequal(history(1:2,2), [400; 600]), ...
    'Test 12: indici falliti');

assert(all(abs(history(1:2,3) - [320; 560]) < tol), ...
    'Test 12: durata del test fallita');

assert(all(abs(history(1:2,4) - [480; 240]) < tol), ...
    'Test 12: durata del complement fallita');

%% Ritardo non nullo e filtraggio a 0.15 Hz
N = 900;
n = 0:N-1;
delay = 2;

sbp = 100 + 10*sin(2*pi*n/40);

ibi = 1000 + 100*sin(2*pi*(n-delay)/40) + ...
    5*cos(2*pi*(n-delay)/20);

ref_error_pos = 1;
ref_error_neg = 1;

[t_opt, history, ~] = optimalRecordingTime( ...
    sbp, ibi, sbp_threshold, ibi_threshold, min_length, ...
    fc, delay, ref_error_pos, ref_error_neg, ...
    min_time, tolerance_time);

assert(isequal(history(:,2), [450; 225]), ...
    'Test 13: partizionamento fallito');

for ii = 1:size(history,1)

    test_end = history(ii,2);

    sbp_test = sbp(1:test_end);
    ibi_test = ibi(1:test_end);

    [sbp_filtered, ibi_filtered, ~, ~] = ...
        movingAverageFilter(sbp_test, ibi_test, fc);

    results = delayedSequenceMethod( ...
        sbp_filtered, ibi_filtered, sbp_threshold, ...
        ibi_threshold, min_length, delay);

    expected_error_pos = results(delay+1,4);
    expected_error_neg = results(delay+1,5);

    assert(abs(history(ii,5) - expected_error_pos) < tol, ...
        'Test 13: errore positivo fallito');

    assert(abs(history(ii,6) - expected_error_neg) < tol, ...
        'Test 13: errore negativo fallito');

end

expected_time = sum(ibi(1:225))/1000;

assert(abs(t_opt - expected_time) < tol, ...
    'Test 13: t_opt fallito');

%% Riferimento calcolato dalla registrazione completa
N = 900;
n = 0:N-1;
delay = 2;

sbp = 100 + 10*sin(2*pi*n/40);

ibi = 1000 + 100*sin(2*pi*(n-delay)/40) + ...
    5*cos(2*pi*(n-delay)/20);

[sbp_filtered, ibi_filtered, ~, ~] = ...
    movingAverageFilter(sbp, ibi, fc);

reference_results = delayedSequenceMethod( ...
    sbp_filtered, ibi_filtered, sbp_threshold, ...
    ibi_threshold, min_length, 0);

ref_error_pos = reference_results(1,4);
ref_error_neg = reference_results(1,5);

[t_opt, history, t_paper] = optimalRecordingTime( ...
    sbp, ibi, sbp_threshold, ibi_threshold, min_length, ...
    fc, delay, ref_error_pos, ref_error_neg, ...
    min_time, tolerance_time);

assert(~isnan(t_opt), 'Test 14: t_opt non definito');

assert(t_opt >= min_time, ...
    'Test 14: durata minima non rispettata');

assert(t_opt < sum(ibi)/1000, ...
    'Test 14: riduzione della durata fallita');

accepted_rows = history(history(:,7) == 1,:);

assert(~isempty(accepted_rows), ...
    'Test 14: nessun segmento accettato');

assert(all(accepted_rows(:,5) < ref_error_pos), ...
    'Test 14: criterio positivo fallito');

assert(all(accepted_rows(:,6) < ref_error_neg), ...
    'Test 14: criterio negativo fallito');

assert(abs(t_opt - min(accepted_rows(:,3))) < tol, ...
    'Test 14: selezione durata ottimale fallita');

assert(abs(t_opt - sum(ibi(1:225))/1000) < tol, ...
    'Test 14: durata attesa fallita');

%%
disp('Tutti i 14 test di optimalRecordingTime sono stati superati!');