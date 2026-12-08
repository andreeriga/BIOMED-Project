%% Configuration
clear; close all; clc;

cfg.data_folder = fullfile("data", "EuroBaVar");
cfg.samples = "all";                     % "A001" or ["A001" "A002" "B001"]
cfg.exclude_subjects = strings(0,1);
cfg.fs = 500;

%% Peak detection
cfg.threshold = 16000;
cfg.min_distance_time = [0.35 0.30];     % Supine, Standing
cfg.search_time = 0.1;
cfg.smooth_samples = 37;

cfg.peak_overrides = table('Size',[0 6], ...
    'VariableTypes',{'string','string','double','double','double','double'}, ...
    'VariableNames',{'Subject','Posture','Threshold','MinDistance','SearchTime','SmoothSamples'});

%% Sequence method and optimal recording time
cfg.fc = 0.15;
cfg.sbp_threshold = 1;
cfg.ibi_threshold = 4;
cfg.min_length = 3;
cfg.max_delay = 5;
cfg.min_time = 180;
cfg.tolerance_time = 10;

%% Output
cfg.make_figures = true;
cfg.inspect_subject = "A001";           % "" disables the individual figures
cfg.inspect_time = [145 150];
cfg.save_results = true;
cfg.output_folder = "results";

%% Run
cfg.peak_overrides = readtable('peak_overrides.csv', ...
    'TextType', 'string');
out = runPipeline(cfg);


%% Calibration

% [cfg.peak_overrides, calibration_report] = ...
%     calibratePeakDetection(cfg);
% 
% writetable(cfg.peak_overrides, 'peak_overrides.csv');
% writetable(calibration_report, 'calibration_report.csv');