function out = runPipeline(cfg)
% Process selected EuroBaVar subjects and return the individual and group results.
data_folder = cfg.data_folder;
fs = cfg.fs; fc = cfg.fc;
sbp_threshold = cfg.sbp_threshold; ibi_threshold = cfg.ibi_threshold;
min_length = cfg.min_length; max_delay = cfg.max_delay;
min_time = cfg.min_time; tolerance_time = cfg.tolerance_time;
threshold = cfg.threshold; min_distance_time = cfg.min_distance_time;
search_time = cfg.search_time; smooth_samples = cfg.smooth_samples;
inspect_subject = upper(string(cfg.inspect_subject)); inspect_time = cfg.inspect_time;
exclude_subjects = cfg.exclude_subjects; peak_overrides = cfg.peak_overrides;

%% Select available pairs
subjects = [compose("A%03d",(1:8)'); compose("B%03d",(1:13)')];
requested = unique(upper(string(cfg.samples(:))),'stable');
if ~isequal(requested,"ALL")
    assert(~any(requested=="ALL"),'Use "all" alone or a list of subject IDs.');
    subjects = requested;
end
subjects = subjects(~ismember(subjects,upper(string(cfg.exclude_subjects))));
postures = ["L" "S"]; conditions = ["Supine" "Standing"];
files = dir(fullfile(data_folder,"continuous","*"));
files = files(~[files.isdir]); names = string({files.name});
beat_files = dir(fullfile(data_folder,"beat_to_beat","*"));
beat_files = beat_files(~[beat_files.isdir]); beat_names = string({beat_files.name});
available = false(size(subjects));
for i = 1:numel(subjects)
    available(i) = all(ismember(lower(subjects(i)+postures+"C.txt"),lower(names)));
end
if any(~available)
    warning('Missing continuous L/S pairs: %s',char(strjoin(subjects(~available),', ')));
end
subjects = subjects(available);
N = numel(subjects); delays = (0:max_delay)'; D = numel(delays);
assert(N>0,'No continuous L/S pairs found. Extract the TXT files first.');

%% Processing
F = nan(D,9,N,2); O = nan(D,5,N,2); S = nan(D,9,N,2);
H = cell(N,2); Tref = nan(N,2); best_time = nan(N,2); best_delay = nan(N,2);
QC = table(); results = table();
columns = {'Delay','BRS_pos','BRS_neg','Error_pos','Error_neg', ...
    'N_seq_pos','N_seq_neg','N_points_pos','N_points_neg'};
for i = 1:N
    for p = 1:2
        subject = subjects(i); posture = postures(p);
        idx = find(strcmpi(names,subject+posture+"C.txt"),1);
        X = readmatrix(fullfile(data_folder,"continuous",names(idx)));
        if size(X,2)<2 || size(X,1)<3
            warning('%s %s: invalid TXT, skipped.',char(subject),char(conditions(p)));
            continue
        end
        bp = X(:,1)';
        if any(isnan(bp) | isinf(bp))
            warning('%s %s: invalid ABP, skipped.',char(subject),char(conditions(p)));
            continue
        end
        pars = [threshold min_distance_time(p) search_time smooth_samples];
        k = find(peak_overrides.Subject==subject & peak_overrides.Posture==posture,1);
        if ~isempty(k), pars = peak_overrides{k,3:6}; end
        [peaks,det,candidates] = peakDetection(bp,fs,pars(1),pars(2),pars(3),pars(4));
        peaks = peaks(:)';
        [sbp,ibi] = featureExtraction(bp,peaks,fs);
        sbp = sbp(:)'; ibi = ibi(:)';
        ref_n = NaN; ref_rr_mean = NaN; ref_rr_std = NaN; ref_sbp_mean = NaN;
        k = find(strcmpi(beat_names,subject+posture+"B.txt"),1);
        if ~isempty(k)
            B = readmatrix(fullfile(data_folder,"beat_to_beat",beat_names(k)));
            ref_n = size(B,1); ref_rr_mean = mean(B(:,1))*1000;
            ref_rr_std = std(B(:,1))*1000; ref_sbp_mean = mean(B(:,2));
        end
        if isempty(ibi)
            warning('%s %s: no IBI pairs, skipped.',char(subject),char(conditions(p)));
            continue
        end
        Tref(i,p) = sum(ibi)/1000;
        count_diff = 100*(numel(ibi)-ref_n)/ref_n;
        flag = any(ibi<0.65*median(ibi) | ibi>1.5*median(ibi)) || ...
            abs(count_diff)>5 || std(ibi)>2*ref_rr_std || any(ibi<=0);
        Q = table(subject,conditions(p),numel(ibi),ref_n,count_diff, ...
            mean(sbp),ref_sbp_mean,mean(ibi),ref_rr_mean,std(ibi),ref_rr_std, ...
            min(ibi),max(ibi),Tref(i,p)/60,flag,pars(1),pars(2),pars(3),pars(4), ...
            'VariableNames',{'Subject','Condition','N_pairs','N_ref','Count_diff_pct', ...
            'SBP_mean','SBP_ref_mean','IBI_mean','RR_ref_mean','IBI_std','RR_ref_std', ...
            'IBI_min','IBI_max','Reference_min','Review','Threshold','MinDistance','SearchTime','SmoothSamples'});
        QC = [QC; Q];
        if flag, warning('%s %s: review detected peaks.',char(subject),char(conditions(p))); end
        M = round((1000/mean(ibi))/fc);
        if any(ibi<=0) || M<1 || numel(ibi)-M+1<min_length+max_delay
            warning('%s %s: insufficient valid beat pairs.',char(subject),char(conditions(p)));
            continue
        end
        [sf,ibf,M] = movingAverageFilter(sbp,ibi,fc);
        F(:,:,i,p) = delayedSequenceMethod(sf,ibf,sbp_threshold,ibi_threshold,min_length,max_delay);
        [O(:,:,i,p),H{i,p},best_time(i,p),best_delay(i,p)] = ...
            optimalRecordingTimeAnalysis(sbp,ibi,sbp_threshold,ibi_threshold, ...
            min_length,fc,max_delay,min_time,tolerance_time);

        for d = 1:D
            histories = H{i,p};
            h = histories{d};
            accepted = find(h(:,7)==1);
            if isempty(accepted) || isnan(O(d,2,i,p)), continue; end
            [~,k] = min(h(accepted,3));
            n = h(accepted(k),2);
            [s_short,i_short] = movingAverageFilter(sbp(1:n),ibi(1:n),fc);
            R = delayedSequenceMethod(s_short,i_short,sbp_threshold,ibi_threshold,min_length,delays(d));
            S(d,:,i,p) = R(end,:);
        end
        R = array2table(F(:,:,i,p),'VariableNames',columns);
        R.Subject = repmat(subject,D,1); R.Condition = repmat(conditions(p),D,1);
        R.T_ref_s = repmat(Tref(i,p),D,1); R.T_opt_s = O(:,2,i,p);
        R.T_paper_s = O(:,3,i,p); R.Iterations = O(:,4,i,p); R.Accepted = O(:,5,i,p);
        R.BRS_short_pos = S(:,2,i,p); R.BRS_short_neg = S(:,3,i,p);
        R.Error_short_pos = S(:,4,i,p); R.Error_short_neg = S(:,5,i,p);
        R.Reduction_pct = 100*(1-R.T_opt_s./R.T_ref_s);
        R.Reduction_vs_delay0_pct = 100*(1-R.T_opt_s./R.T_opt_s(1));
        R.N_seq_per_min = (R.N_seq_pos+R.N_seq_neg)/(Tref(i,p)/60);
        R.N_points_per_min = (R.N_points_pos+R.N_points_neg)/(Tref(i,p)/60);
        results = [results; R];
        if cfg.make_figures && subject==inspect_subject
            t = (0:numel(bp)-1)/fs;
            if ~exist('inspect_figure','var')
                inspect_figure = figure('Name',"Peak detection - "+inspect_subject);
            end
            figure(inspect_figure); subplot(2,2,2*p-1);
            plot(t,bp); hold on; plot(t(candidates),bp(candidates),'x');
            plot(t(peaks),bp(peaks),'o'); xlim(inspect_time); grid on;
            title("ABP - "+conditions(p),'FontWeight','normal'); ylabel('mmHg'); xlabel('Time [s]');
            legend('ABP','Candidates','Peaks','Location','best');
            subplot(2,2,2*p); plot(t,det); hold on;
            plot(t(candidates),det(candidates),'x'); yline(pars(1),'--'); xlim(inspect_time); grid on;
            title("Detection - "+conditions(p),'FontWeight','normal'); ylabel('mmHg/s^2'); xlabel('Time [s]');
            if p==1
                example = struct('bp',bp,'t',t,'peaks',peaks,'sbp',sbp,'ibi',ibi,'sf',sf,'ibf',ibf,'M',M);
            end
        end
    end
end
assert(~isempty(results),'No analyzable recordings.');
results = movevars(results,{'Subject','Condition'},'Before','Delay');
disp(QC);
disp(results(results.Subject==inspect_subject,:));
summary = table(repelem(subjects,2),repmat(conditions',N,1), ...
    reshape(Tref',[],1)/60,reshape(best_time',[],1)/60,reshape(best_delay',[],1), ...
    reshape((100*(1-best_time./Tref))',[],1), ...
    'VariableNames',{'Subject','Condition','Reference_min','Optimal_min','Best_delay','Reduction_pct'});
disp(summary);

%% Figure 1 - Sequence method example (delay 0)
if cfg.make_figures && exist('example','var')
    E = example;
    [pos,neg] = sequenceDetection(E.sf,E.ibf,sbp_threshold,ibi_threshold,min_length);
    figure('Name','Figure 1 - Sequence method');
    subplot(3,1,1); plot(E.t,E.bp); hold on;
    plot(E.t(E.peaks),E.bp(E.peaks),'o'); xlim(inspect_time); grid on;
    title(inspect_subject+" - Supine",'FontWeight','normal'); ylabel('mmHg'); xlabel('Time [s]');
    subplot(3,1,2); hold on;
    yyaxis left; plot(E.sf); ylabel('SBP [mmHg]');
    yyaxis right; plot(E.ibf); ylabel('IBI [ms]');
    seq = [pos;neg]; [~,order] = sort(seq(:,1)); seq = seq(order,:);
    if ~isempty(seq)
        a = max(1,seq(1,1)-5); b = min(numel(E.sf),a+80);
        xlim([a b]);
        for k = 1:size(seq,1)
            if seq(k,1)<=b && seq(k,2)>=a
                xregion(seq(k,1),seq(k,2),'FaceAlpha',0.10);
            end
        end
    end
    xlabel('Filtered beat number'); grid on;
    subplot(3,1,3); hold on;
    sets = {pos,neg}; markers = {'o','s'}; C = colororder(gca);
    for p = 1:2
        seq = sets{p};
        for k = 1:size(seq,1)
            idx = seq(k,1):seq(k,2); x = E.sf(idx); y = E.ibf(idx);
            plot(x,y,markers{p},'Color',C(p,:));
            xx = sort(x); plot(xx,polyval(polyfit(x,y,1),xx),'Color',C(p,:));
        end
    end
    xlabel('SBP [mmHg]'); ylabel('IBI [ms]'); grid on;
end

%% Figure 3 - Full recordings (mean +/- SD)
if cfg.make_figures
    figure('Name','Figure 3 - Full recordings');
    metric_cols = [2 3;6 7;8 9]; labels = {'BRS [ms/mmHg]','Number of sequences','Number of points'};
    for m = 1:3
        ax = gobjects(1,2);
        for p = 1:2
            ax(p) = subplot(3,2,2*(m-1)+p); hold on;
            for s = 1:2
                V = reshape(F(:,metric_cols(m,s),:,p),D,N);
                groupErrorbar(delays,V,s);
            end
            if m==1, title(conditions(p),'FontWeight','normal'); end
            if m==1 && p==1, legend('Positive','Negative','Location','best'); end
            ylabel(labels{m}); xlabel('Delay [heartbeats]'); xticks(delays); grid on;
        end
        linkaxes(ax,'y');
    end

    %% Figure 4 - Optimal time and BRS on shortened recordings
    figure('Name','Figure 4 - Optimal recording time');
    ax = gobjects(2,2);
    for p = 1:2
        ax(1,p) = subplot(2,2,p); hold on;
        groupErrorbar(delays,reshape(O(:,2,:,p),D,N)/60,1);
        yline(mean(Tref(:,p),'omitnan')/60,'--','Mean reference'); yline(min_time/60,':','Minimum');
        title(conditions(p),'FontWeight','normal'); ylabel('Optimal time [min]');
        xlabel('Delay [heartbeats]'); xticks(delays); grid on;
        ax(2,p) = subplot(2,2,p+2); hold on;
        for s = 1:2
            groupErrorbar(delays,reshape(S(:,s+1,:,p),D,N),s);
        end
        if p==1, legend('Positive','Negative','Location','best'); end
        ylabel('BRS [ms/mmHg]'); xlabel('Delay [heartbeats]'); xticks(delays); grid on;
    end
    linkaxes(ax(1,:),'y'); linkaxes(ax(2,:),'y');
end

%% Figure 5 - Correlations (descriptive Pearson r)
if cfg.make_figures, figure('Name','Figure 5 - Correlations'); end
x = nan(N,2); sd = nan(N,2);
for i = 1:N
    for p = 1:2
        q = QC(QC.Subject==subjects(i) & QC.Condition==conditions(p),:);
        if ~isempty(q), x(i,p)=q.IBI_mean/1000; sd(i,p)=q.IBI_std/1000; end
    end
end
labels = {'IBI SD [s]','BRS +','Error +','BRS -','Error -'};
correlations = nan(5,D);
for d = 1:D
    Y = {sd,reshape(F(d,2,:,:),N,2),reshape(F(d,4,:,:),N,2), ...
        reshape(F(d,3,:,:),N,2),reshape(F(d,5,:,:),N,2)};
    for m = 1:5
        y = Y{m};
        ok = ~isnan(x(:)) & ~isnan(y(:)) & ~isinf(x(:)) & ~isinf(y(:));
        if nnz(ok)>2
            C = corrcoef(x(ok),y(ok)); correlations(m,d)=C(1,2);
        end
        if cfg.make_figures
            subplot(5,D,(m-1)*D+d); hold on;
            for p = 1:2, plot(x(:,p),y(:,p),'o'); end
            title(sprintf('d=%d, r=%.2f',delays(d),correlations(m,d)),'FontWeight','normal');
            if d==1, ylabel(labels{m}); end
            if m==5, xlabel('Mean IBI [s]'); end
            if m==1 && d==1, legend('Supine','Standing','Location','best'); end
            grid on;
        end
    end
end

%% Quantification - paired comparisons
performance = table();
for p = 1:2
    V = {reshape(F(:,6,:,p)+F(:,7,:,p),D,N), ...
        reshape(F(:,8,:,p)+F(:,9,:,p),D,N), ...
        reshape(F(:,4,:,p),D,N),reshape(F(:,5,:,p),D,N), ...
        reshape(O(:,2,:,p),D,N)/60, ...
        reshape(F(:,2,:,p),D,N),reshape(F(:,3,:,p),D,N)};
    metrics = ["Sequences" "Points" "Error_pos" "Error_neg" "T_opt_min" "BRS_pos" "BRS_neg"];
    for m = 1:numel(V)
        for d = 2:D
            performance = [performance; pairedComparison(conditions(p),metrics(m), ...
                delays(d),V{m}(1,:),V{m}(d,:),max_delay)];
        end
    end
    for s = 1:2
        for d = 1:D
            performance = [performance; pairedComparison(conditions(p),"Short_minus_full_BRS_"+string(s), ...
                delays(d),reshape(F(d,s+1,:,p),1,N),reshape(S(d,s+1,:,p),1,N),D)];
        end
    end
end
for s = 1:2
    for d = 1:D
        performance = [performance; pairedComparison("Standing_minus_Supine","BRS_"+string(s), ...
            delays(d),reshape(F(d,s+1,:,1),1,N),reshape(F(d,s+1,:,2),1,N),D)];
    end
end
disp(performance);

%% Group summary (available subjects per delay and metric)
group_stats = table();
metrics = [string(columns(2:9)),"T_opt_min","BRS_short_pos","BRS_short_neg"];
for p = 1:2
    V = cat(2,F(:,2:9,:,p),O(:,2,:,p)./60,S(:,2:3,:,p));
    for m = 1:numel(metrics)
        A = reshape(V(:,m,:),D,N);
        group_stats = [group_stats; table(repmat(conditions(p),D,1),delays, ...
            repmat(metrics(m),D,1),sum(~isnan(A),2),mean(A,2,'omitnan'), ...
            std(A,0,2,'omitnan'),'VariableNames',{'Condition','Delay','Metric','N','Mean','SD'})];
    end
end

%% Output and save results
out = struct();
out.cfg = cfg;
out.subjects = subjects;
out.conditions = conditions;
out.delays = delays;
out.F = F;
out.O = O;
out.S = S;
out.H = H;
out.Tref = Tref;
out.best_time = best_time;
out.best_delay = best_delay;
out.QC = QC;
out.results = results;
out.summary = summary;
out.performance = performance;
out.group_stats = group_stats;
out.correlations = correlations;

if cfg.save_results
    folder = cfg.output_folder;
    if ~isfolder(folder), mkdir(folder); end
    writetable(QC,fullfile(folder,'quality_control.csv'));
    writetable(results,fullfile(folder,'sequence_results.csv'));
    writetable(summary,fullfile(folder,'optimal_time_summary.csv'));
    writetable(performance,fullfile(folder,'paired_comparisons.csv'));
    writetable(group_stats,fullfile(folder,'group_summary.csv'));
    save(fullfile(folder,'EuroBaVar_results.mat'),'-struct','out');
end
end

%% Local plotting and statistics helpers
function groupErrorbar(x,V,s)
    markers = {'o','s'};
    mu = mean(V,2,'omitnan'); sigma = std(V,0,2,'omitnan');
    sigma(sum(~isnan(V),2)<2) = 0;
    errorbar(x+0.12*(s-1),mu,sigma,markers{s},'LineStyle','none','CapSize',5);
end

function T = pairedComparison(condition,metric,delay,a,b,n_tests)
    ok = ~isnan(a) & ~isnan(b) & ~isinf(a) & ~isinf(b);
    a = a(ok); b = b(ok); delta = b-a;
    n = numel(delta); p = NaN;
    if n>=2 && exist('signrank','file')==2 && license('test','Statistics_Toolbox')
        if all(delta==0), p=1; else, p=signrank(b,a); end
    end
    adjusted = NaN; if ~isnan(p), adjusted=min(1,n_tests*p); end
    T = table(condition,metric,delay,n,mean(a),mean(b),mean(delta),p,adjusted, ...
        'VariableNames',{'Condition','Metric','Delay','N_paired','Mean_A','Mean_B', ...
        'Mean_difference','P_raw','P_Bonferroni'});
end
