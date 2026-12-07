% Test di optimalRecordingTimeAnalysis

sbp_threshold = 1;
ibi_threshold = 4;
min_length = 3;

fc = 0.15;
max_delay = 5;
min_time = 180;
tolerance_time = 10;
tol = 1e-10;

N = 900;
n = 0:N-1;
delay_true = 2;

sbp = 100 + 10*sin(2*pi*n/40);

ibi = 1000 + 100*sin(2*pi*(n-delay_true)/40) + ...
    5*cos(2*pi*(n-delay_true)/20);

%% Integrazione e raccolta dei risultati

[results, histories, best_time, best_delay] = ...
    optimalRecordingTimeAnalysis(sbp, ibi, ...
    sbp_threshold, ibi_threshold, min_length, ...
    fc, max_delay, min_time, tolerance_time);

assert(isequal(size(results), [6 5]), ...
    'Test 1: dimensione results fallita');

assert(isequal(size(histories), [6 1]), ...
    'Test 1: dimensione histories fallita');

assert(isequal(results(:,1), (0:5)'), ...
    'Test 1: ritardi falliti');

[sbp_filtered, ibi_filtered, ~, ~] = ...
    movingAverageFilter(sbp, ibi, fc);

reference_results = delayedSequenceMethod( ...
    sbp_filtered, ibi_filtered, sbp_threshold, ...
    ibi_threshold, min_length, 0);

ref_error_pos = reference_results(1,4);
ref_error_neg = reference_results(1,5);

for delay = 0:max_delay

    ii = delay + 1;

    [expected_time, expected_history, expected_paper] = ...
        optimalRecordingTime(sbp, ibi, ...
        sbp_threshold, ibi_threshold, min_length, ...
        fc, delay, ref_error_pos, ref_error_neg, ...
        min_time, tolerance_time);

    expected_row = [delay, expected_time, expected_paper, ...
        size(expected_history,1), sum(expected_history(:,7))];

    assert(isequaln(results(ii,:), expected_row), ...
        'Test 1: raccolta dei risultati fallita');

    assert(isequaln(histories{ii}, expected_history), ...
        'Test 1: salvataggio dello storico fallito');

end

%% Selezione del tempo e del ritardo migliori

valid_times = results(~isnan(results(:,2)),2);

expected_time = min(valid_times);

optimal_rows = results(:,2) == expected_time;

expected_delay = min(results(optimal_rows,1));

assert(any(isnan(results(:,2))), ...
    'Test 2: assenza di NaN');

assert(sum(optimal_rows) >= 2, ...
    'Test 2: assenza di parita');

assert(abs(best_time - expected_time) < tol, ...
    'Test 2: best_time fallito');

assert(best_delay == expected_delay, ...
    'Test 2: best_delay e gestione della parita falliti');

%% Nessun risultato valido

min_time_test = 600;

[results, histories, best_time, best_delay] = ...
    optimalRecordingTimeAnalysis(sbp, ibi, ...
    sbp_threshold, ibi_threshold, min_length, ...
    fc, max_delay, min_time_test, tolerance_time);

assert(all(isnan(results(:,2))), ...
    'Test 3: tempi ottimali non validi falliti');

assert(isnan(best_time), ...
    'Test 3: best_time fallito');

assert(isnan(best_delay), ...
    'Test 3: best_delay fallito');

assert(all(results(:,4) == 0), ...
    'Test 3: conteggio iterazioni fallito');

assert(all(results(:,5) == 0), ...
    'Test 3: conteggio segmenti accettati fallito');

assert(all(cellfun(@isempty, histories)), ...
    'Test 3: gestione storici vuoti fallita');

%%
disp('Tutti i 3 test di optimalRecordingTimeAnalysis sono stati superati!');