function [overrides, report] = calibratePeakDetection(cfg)
subjects = [compose("A%03d",(1:8)'); compose("B%03d",(1:13)')];
if ~isequal(upper(string(cfg.samples)),"ALL")
    subjects = unique(upper(string(cfg.samples(:))),'stable');
end
subjects = subjects(~ismember(subjects,upper(string(cfg.exclude_subjects))));
postures = ["L" "S"]; conditions = ["Supine" "Standing"];
C = dir(fullfile(cfg.data_folder,"continuous","*")); C = C(~[C.isdir]);
B = dir(fullfile(cfg.data_folder,"beat_to_beat","*")); B = B(~[B.isdir]);
cn = string({C.name}); bn = string({B.name});
overrides = cfg.peak_overrides;
report = table();
fs = cfg.fs;

for i = 1:numel(subjects)
    subject = subjects(i);
    if ~all(ismember(lower(subject+postures+"C.txt"),lower(cn))), continue; end
    for p = 1:2
        posture = postures(p);
        c = find(strcmpi(cn,subject+posture+"C.txt"),1);
        b = find(strcmpi(bn,subject+posture+"B.txt"),1);
        if isempty(b)
            warning('%s %s: no matching beat-to-beat file.',char(subject),char(posture));
            continue
        end
        X = readmatrix(fullfile(cfg.data_folder,"continuous",cn(c)));
        R = readmatrix(fullfile(cfg.data_folder,"beat_to_beat",bn(b)));
        bp = X(:,1)'; rr = 1000*R(:,1)'; sbp_ref = R(:,2)';
        if numel(rr)<3 || any(isnan([bp rr sbp_ref]) | isinf([bp rr sbp_ref])) || any(rr<=0)
            warning('%s %s: invalid data, skipped.',char(subject),char(posture));
            continue
        end
        initial = [cfg.threshold cfg.min_distance_time(p) cfg.search_time cfg.smooth_samples];
        k = find(overrides.Subject==subject & overrides.Posture==posture,1);
        if ~isempty(k), initial = overrides{k,3:6}; end

        [before, score_before, review_before] = evaluate(bp,fs,initial,rr,sbp_ref);
        best = initial; best_stats = before; best_score = score_before; review = review_before;
        if review_before
            thresholds = cfg.threshold * [0.25 0.5 0.75 1 1.5 2 3];
            distances = unique([initial(2), median(rr)/1000 * [0.40 0.50 0.55 0.65]]);
            for threshold = thresholds
                for distance = distances
                    pars = [threshold distance initial(3:4)];
                    [v, score, flag] = evaluate(bp,fs,pars,rr,sbp_ref);
                    if score < best_score
                        best = pars; best_stats = v; best_score = score; review = flag;
                    end
                end
            end
        end
        if isinf(best_score)
            warning('%s %s: no usable candidate.',char(subject),char(posture));
            continue
        end
        overrides(overrides.Subject==subject & overrides.Posture==posture,:) = [];
        row = table(subject,posture,best(1),best(2),best(3),best(4), ...
            'VariableNames',overrides.Properties.VariableNames);
        overrides = [overrides; row];
        Q = table(subject,conditions(p),numel(rr),before(1),best_stats(1), ...
            mean(rr),before(2),best_stats(2),std(rr),before(3),best_stats(3), ...
            mean(sbp_ref),before(4),best_stats(4),best_stats(5),best_stats(6), ...
            score_before,best_score,review_before,review, ...
            'VariableNames',{'Subject','Condition','N_ref','N_before','N_after', ...
            'RR_ref_mean','IBI_mean_before','IBI_mean_after','RR_ref_std','IBI_std_before','IBI_std_after', ...
            'SBP_ref_mean','SBP_mean_before','SBP_mean_after','IBI_min_after','IBI_max_after', ...
            'Score_before','Score_after','Review_before','Review_after'});
        report = [report; Q];
        fprintf('%s %s: %.3f -> %.3f, Review = %d\n',char(subject),char(posture),score_before,best_score,review);

        if cfg.make_figures && subject==upper(string(cfg.inspect_subject))
            [peaks,det,candidates] = peakDetection(bp,fs,best(1),best(2),best(3),best(4));
            showExtremes(X,fs,peaks,det,candidates,best(1),subject,conditions(p));
        end
    end
end
disp(report);
end

function [v, score, review] = evaluate(bp,fs,pars,rr,sbp_ref)
peaks = peakDetection(bp,fs,pars(1),pars(2),pars(3),pars(4));
[sbp,ibi] = featureExtraction(bp,peaks,fs);
v = [numel(ibi),nan(1,5)]; score = Inf; review = true;
if numel(ibi)<3 || any(ibi<=0), return; end
v = [numel(ibi),mean(ibi),std(ibi),mean(sbp),min(ibi),max(ibi)];
med = median(rr);
outliers = @(x) mean(x<0.65*med | x>1.5*med);
score = abs(v(1)/numel(rr)-1) + abs(v(2)/mean(rr)-1) + ...
    0.5*abs(log(max(v(3),1)/max(std(rr),1))) + ...
    abs(v(4)-mean(sbp_ref))/max(abs(mean(sbp_ref)),1) + ...
    2*abs(outliers(ibi)-outliers(rr));
review = abs(v(1)/numel(rr)-1)>0.05 || v(3)>2*std(rr) || ...
    any(ibi<0.65*median(ibi) | ibi>1.5*median(ibi));
end

function showExtremes(X,fs,peaks,det,candidates,threshold,subject,condition)
t = (0:size(X,1)-1)/fs;
ibi = diff(peaks)/fs;
[~,a] = min(ibi); [~,b] = max(ibi);
indices = [a b]; labels = ["Shortest IBI" "Longest IBI"];
figure('Name',subject+" - "+condition);
for j = 1:2
    k = indices(j);
    center = mean(t(peaks(k:k+1))); half = max(2.5,ibi(k)/2+1);
    limits = [max(0,center-half),min(t(end),center+half)];
    subplot(3,2,j); plot(t,X(:,1)); hold on;
    plot(t(candidates),X(candidates,1),'x'); plot(t(peaks),X(peaks,1),'o');
    title(sprintf('%s: %.0f ms',char(labels(j)),1000*ibi(k)),'FontWeight','normal');
    ylabel('ABP [mmHg]'); xlim(limits); grid on;
    subplot(3,2,j+2); plot(t,det); hold on;
    plot(t(candidates),det(candidates),'x'); yline(threshold,'--');
    ylabel('Detection [mmHg/s^2]'); xlim(limits); grid on;
    subplot(3,2,j+4); plot(t,X(:,2));
    ylabel('ECG'); xlabel('Time [s]'); xlim(limits); grid on;
end
end