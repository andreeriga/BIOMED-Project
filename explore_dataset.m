data_folder = fullfile("data", "EuroBaVar");

sample = "A001";

supine = "L";
standing = "S";

continuous_ending = "C.txt";
beat_ending = "B.txt";

continuous_sample_supine = sample + supine + continuous_ending; 
continuous_sample_standing = sample + standing + continuous_ending;
beat_sample_supine = sample + supine + beat_ending;
beat_sample_standing = sample + standing + beat_ending; 

continuous_path_supine = fullfile(data_folder, "continuous", continuous_sample_supine);
continuous_path_standing = fullfile(data_folder, "continuous", continuous_sample_standing);
beat_path_supine = fullfile(data_folder, "beat_to_beat", beat_sample_supine);
beat_path_standing = fullfile(data_folder, "beat_to_beat", beat_sample_standing);

fs = 500;

X_cont_supine = readmatrix(continuous_path_supine);
X_cont_standing = readmatrix(continuous_path_standing);

bp_supine = X_cont_supine(:,1)'; 
ecg_supine = X_cont_supine(:,2)';

bp_standing = X_cont_standing(:,1)'; 
ecg_standing = X_cont_standing(:,2)';

t_supine = (0:length(bp_supine)-1)/fs;
t_standing = (0:length(bp_standing)-1)/fs;

% X_beat_supine = readmatrix(beat_path_supine);

figure;
subplot(2,1,1);
plot(t_supine, bp_supine);
ylabel('mmHg');
title('Supine');

subplot(2,1,2);
plot(t_standing, bp_standing);
ylabel('mmHg');
title('Standing');

start_time = 60;
end_time = 65;

idx_supine = (t_supine >= start_time) & (t_supine <= end_time);
idx_standing = (t_standing >= start_time) & (t_standing <= end_time);

figure;

subplot(2,2,1);
plot(t_supine(idx_supine), bp_supine(idx_supine));
title('ABP - Supine', 'FontWeight', 'normal');
ylabel('Pressure [mmHg]');
grid on;

subplot(2,2,2);
plot(t_standing(idx_standing), bp_standing(idx_standing));
title('ABP - Standing', 'FontWeight', 'normal');
ylabel('Pressure [mmHg]');
grid on;

subplot(2,2,3);
plot(t_supine(idx_supine), ecg_supine(idx_supine));
title('ECG - Supine', 'FontWeight', 'normal');
ylabel('ECG [mV]');
xlabel('Time [s]');
grid on;

subplot(2,2,4);
plot(t_standing(idx_standing), ecg_standing(idx_standing));
title('ECG - Standing', 'FontWeight', 'normal');
ylabel('ECG [mV]');
xlabel('Time [s]');
grid on;

linkaxes(findall(gcf, 'Type', 'axes'), 'x');
xlim([start_time end_time]);