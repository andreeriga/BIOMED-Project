fs = 200;
threshold = 2500;
min_distance_time = 0.3;
search_time = 0.1;
smooth_samples = 1;

%% Picchi noti con ampiezze differenti

n = 1:900;

expected_peaks = [151 351 581 781];
amplitudes = [35 25 45 30];

bp = 80 * ones(size(n));

for ii = 1:length(expected_peaks)
    bp = bp + amplitudes(ii) * ...
        exp(-0.5*((n-expected_peaks(ii))/12).^2);
end

[peak_idx, detection_signal, candidate_idx] = ...
    peakDetection(bp, fs, threshold, ...
    min_distance_time, search_time, smooth_samples);

assert(isequal(peak_idx(:)', expected_peaks), ...
    'Test 1: identificazione dei picchi fallita');

assert(isequal(candidate_idx(:)', expected_peaks), ...
    'Test 1: identificazione dei candidati fallita');

assert(length(detection_signal) == length(bp), ...
    'Test 1: lunghezza detection_signal errata');

assert(all(detection_signal >= 0), ...
    'Test 1: rettificazione fallita');

%% Raffinamento, estremi e distanza minima

pulse = [80 81 83 90 100 104 103 101 96 88 80];

bp = 80 * ones(1,70);

bp(1:11) = pulse;
bp(60:70) = 80 + 1.2*(fliplr(pulse)-80);

threshold_test = 5.5 * fs^2;
search_time_test = 0.04;

[peak_idx, ~, candidate_idx] = ...
    peakDetection(bp, fs, threshold_test, ...
    0.1, search_time_test, 1);

assert(isequal(candidate_idx(:)', [5 66]), ...
    'Test 2: candidati errati');

assert(isequal(peak_idx(:)', [6 65]), ...
    'Test 2: raffinamento o gestione estremi falliti');

[peak_idx, ~, candidate_idx] = ...
    peakDetection(bp, fs, threshold_test, ...
    0.3, search_time_test, 1);

assert(isequal(candidate_idx(:)', [5 66]), ...
    'Test 2: distanza tra candidati errata');

assert(isequal(peak_idx(:)', 65), ...
    'Test 2: controllo distanza minima finale fallito');

disp('Test 2 superato');


%% Assenza di picchi
bp = 100 * ones(1,1000);

[peak_idx, detection_signal, candidate_idx] = ...
    peakDetection(bp, fs, threshold, ...
    min_distance_time, search_time, smooth_samples);

assert(isempty(peak_idx), ...
    'Test 3: rilevati picchi inesistenti');

assert(isempty(candidate_idx), ...
    'Test 3: rilevati candidati inesistenti');

assert(all(detection_signal == 0), ...
    'Test 3: derivata seconda non nulla');

disp('Test 3 superato');

disp('Tutti i test automatici sono stati superati!');

%% Figura per vedere se funziona l'algoritmo progettato
t = 0:1/fs:8-1/fs;

beat_times = [0.5 1.35 2.4 3.3 4.5 5.4 6.45 7.35];
amplitudes = [35 29 42 33 25 37 31 40];

bp = 80 + 1.5*sin(2*pi*0.2*t);

for ii = 1:length(beat_times)

    main_peak = amplitudes(ii) * ...
        exp(-0.5*((t-beat_times(ii))/0.065).^2);

    secondary_peak = 0.18*amplitudes(ii) * ...
        exp(-0.5*((t-beat_times(ii)-0.22)/0.04).^2);

    bp = bp + main_peak + secondary_peak;

end

noise = 0.2*sin(2*pi*37*t) + ...
    0.15*sin(2*pi*71*t);

bp = bp + noise;

threshold_visual = 4500;

smooth_values = [1 15];

figure('Name', 'Peak Detection - Visual Validation', ...
    'Color', 'w');

for ii = 1:length(smooth_values)

    [peak_idx, detection_signal, candidate_idx] = ...
        peakDetection(bp, fs, threshold_visual, ...
        min_distance_time, search_time, smooth_values(ii));

    subplot(2,2,2*ii-1);

    plot(t, bp);
    hold on;

    plot(t(candidate_idx), bp(candidate_idx), 'x');
    plot(t(peak_idx), bp(peak_idx), 'o', 'LineWidth', 1.5);

    for jj = 1:length(beat_times)
        xline(beat_times(jj), ':', 'HandleVisibility', 'off');
    end

    xlabel('Time [s]');
    ylabel('Blood pressure [mmHg]');

    title(sprintf('Smoothing = %d | Peaks = %d', ...
        smooth_values(ii), length(peak_idx)), ...
        'FontWeight', 'normal');

    legend('Blood pressure', 'Candidates', ...
        'Detected peaks', 'Location', 'best');

    grid on;
    xlim([t(1), t(end)]);

    subplot(2,2,2*ii);

    plot(t, detection_signal);
    hold on;

    yline(threshold_visual, '--', 'Threshold');
    plot(t(candidate_idx), ...
        detection_signal(candidate_idx), 'o');

    xlabel('Time [s]');
    ylabel('Detection signal [mmHg/s^2]');

    title(sprintf('Detection signal | M = %d', ...
        smooth_values(ii)), ...
        'FontWeight', 'normal');

    grid on;
    xlim([t(1), t(end)]);

end

linkaxes(findall(gcf, 'Type', 'axes'), 'x');
