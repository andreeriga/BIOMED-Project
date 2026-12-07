fs = 200;
tol = 1e-10;

%% Estrazione e allineamento

bp = 80 * ones(1,800);

peak_idx = [101 281 481 701];
bp(peak_idx) = [112 118 121 116];

[sbp, ibi] = featureExtraction(bp, peak_idx, fs);

expected_sbp = [118 121 116];
expected_ibi = [900 1000 1100];

assert(isequal(sbp, expected_sbp), ...
    'Test 1: estrazione SBP fallita');

assert(all(abs(ibi - expected_ibi) < tol), ...
    'Test 1: calcolo IBI fallito');

assert(length(sbp) == length(ibi), ...
    'Test 1: lunghezze differenti');

assert(all(ibi > 0), ...
    'Test 1: IBI non positivi');
%% Casi limite

bp = 80 * ones(1,400);
bp([101 301]) = [110 120];

% Nessun picco
[sbp, ibi] = featureExtraction(bp, [], fs);

assert(isempty(sbp) && isempty(ibi), ...
    'Test 2: gestione di zero picchi fallita');

% Un solo picco
[sbp, ibi] = featureExtraction(bp, 101, fs);

assert(isempty(sbp) && isempty(ibi), ...
    'Test 2: gestione di un picco fallita');

% Due picchi
[sbp, ibi] = featureExtraction(bp, [101 301], fs);

assert(sbp == 120, ...
    'Test 2: SBP con due picchi errata');

assert(abs(ibi - 1000) < tol, ...
    'Test 2: IBI con due picchi errato');
%% Integration Test

n = 1:900;

expected_peaks = [151 351 581 781];
amplitudes = [35 25 45 30];

bp = 80 * ones(size(n));

for ii = 1:length(expected_peaks)
    bp = bp + amplitudes(ii) * ...
        exp(-0.5*((n-expected_peaks(ii))/12).^2);
end

[peak_idx, ~, ~] = peakDetection( ...
    bp, fs, 2500, 0.3, 0.1, 1);

[sbp, ibi] = featureExtraction(bp, peak_idx, fs);

expected_sbp = [105 125 110];
expected_ibi = [1000 1150 1000];

assert(isequal(peak_idx(:)', expected_peaks), ...
    'Test 3: peak detection fallita');

assert(all(abs(sbp - expected_sbp) < tol), ...
    'Test 3: estrazione SBP fallita');

assert(all(abs(ibi - expected_ibi) < tol), ...
    'Test 3: estrazione IBI fallita');

assert(abs(sum(ibi)/1000 - ...
    (peak_idx(end)-peak_idx(1))/fs) < tol, ...
    'Test 3: durata complessiva errata');

%%
disp('Tutti i test di featureExtraction sono stati superati!');