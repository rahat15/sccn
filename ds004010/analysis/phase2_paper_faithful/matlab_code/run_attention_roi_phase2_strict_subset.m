function out = run_attention_roi_phase2_strict_subset(dataset_dir, subject_ids, results_dir)
% RUN_ATTENTION_ROI_PHASE2_STRICT_SUBSET
% Implements the Phase 2 items that can be supported directly from the
% current dataset using EEGLAB and FieldTrip.

if nargin < 1 || isempty(dataset_dir)
    dataset_dir = fullfile(pwd, 'data');
end
if nargin < 2 || isempty(subject_ids)
    subject_ids = {'sub-1','sub-3','sub-5'};
end
if nargin < 3 || isempty(results_dir)
    results_dir = fullfile(fileparts(mfilename('fullpath')), '..', 'results', 'matlab_strict');
end
if exist(results_dir, 'dir') ~= 7
    mkdir(results_dir);
end

phase2_root = fileparts(fileparts(mfilename('fullpath')));
workspace_root = fileparts(fileparts(phase2_root));

addpath(fullfile(workspace_root, 'external_tools', 'eeglab'));
eeglab nogui;
addpath(fullfile(workspace_root, 'external_tools', 'fieldtrip'));
ft_defaults;

results = table('Size',[0 5], ...
    'VariableTypes',{'string','double','double','double','double'}, ...
    'VariableNames',{'Subject','CentralAuditory','CentralVisual','OccipitalAuditory','OccipitalVisual'});
qc_rows = table('Size',[0 13], ...
    'VariableTypes',{'string','double','double','double','double','double','double','double','string','double','double','string','double'}, ...
    'VariableNames',{'Subject','ChannelsUsedForICAAndCSD','TrialsParsed','TrialsRejectedEarlyTarget', ...
    'TrialsRejectedBadEpoch','TrialsUsed','AuditoryTrialsUsed','VisualTrialsUsed', ...
    'ICARemovedLabels','ICAComponentsComputed','ICAComponentsRemoved','ExclusionReason','MeanFitR2'});

for i = 1:numel(subject_ids)
    sid = string(subject_ids{i});
    subj = process_subject_strict(fullfile(dataset_dir, sid), results_dir);
    if subj.included
        results = [results; {sid, subj.central_auditory, subj.central_visual, subj.occipital_auditory, subj.occipital_visual}]; %#ok<AGROW>
    end
    qc_rows = [qc_rows; subj.qc_summary]; %#ok<AGROW>
end

if isempty(results)
    error('No subjects survived the strict MATLAB Phase 2 inclusion pipeline.');
end

results.CentralDelta = results.CentralVisual - results.CentralAuditory;
results.OccipitalDelta = results.OccipitalVisual - results.OccipitalAuditory;
results.InteractionContrast = results.OccipitalDelta - results.CentralDelta;

group_summary = table( ...
    mean(results.CentralAuditory), mean(results.CentralVisual), ...
    mean(results.OccipitalAuditory), mean(results.OccipitalVisual), ...
    mean(results.CentralDelta), mean(results.OccipitalDelta), ...
    mean(results.InteractionContrast), height(results), ...
    'VariableNames', {'MeanCentralAuditory','MeanCentralVisual','MeanOccipitalAuditory', ...
    'MeanOccipitalVisual','MeanCentralDelta','MeanOccipitalDelta', ...
    'MeanInteractionContrast','SubjectsUsed'});

pilot_anova = compute_pilot_anova_strict(results);
writetable(results, fullfile(results_dir, 'phase2_strict_attention_roi_subject_results.csv'));
writetable(qc_rows, fullfile(results_dir, 'phase2_strict_attention_roi_qc_summary.csv'));
writetable(group_summary, fullfile(results_dir, 'phase2_strict_attention_roi_group_summary.csv'));
writetable(pilot_anova, fullfile(results_dir, 'phase2_strict_attention_roi_pilot_anova.csv'));
make_group_plot_strict(results, fullfile(results_dir, 'phase2_strict_attention_roi_group_plot.png'));

out = struct('results', results, 'qc_summary', qc_rows, 'group_summary', group_summary, 'pilot_anova', pilot_anova);
end

function out = process_subject_strict(subject_dir, results_dir)
[~, sid] = fileparts(subject_dir);
phase2_root = fileparts(fileparts(mfilename('fullpath')));
workspace_root = fileparts(fileparts(phase2_root));
set_file = fullfile(subject_dir, sprintf('%s_task-MAVIS_eeg.set', sid));
events_file = fullfile(subject_dir, sprintf('%s_task-MAVIS_events.tsv', sid));
EEG = load('-mat', set_file);
EEG = eeg_checkset(EEG);
events = readtable(events_file, 'FileType', 'text', 'Delimiter', '\t');
events = unique(events(:, {'sample','value'}), 'rows', 'stable');
events.value = string(events.value);
events = sortrows(events, 'sample');

template = ft_read_sens(fullfile(workspace_root, 'external_tools', 'fieldtrip', 'template', 'electrode', 'standard_1020.elc'));
standard_labels = string(template.label);
keep_labels = string({EEG.chanlocs.labels});
keep_mask = ismember(keep_labels, standard_labels);
EEG = pop_select(EEG, 'channel', find(keep_mask));
[sel_template, sel_eeg] = match_str(template.label, cellstr(string({EEG.chanlocs.labels})));
for idx = 1:numel(sel_eeg)
    EEG.chanlocs(sel_eeg(idx)).X = template.chanpos(sel_template(idx), 1);
    EEG.chanlocs(sel_eeg(idx)).Y = template.chanpos(sel_template(idx), 2);
    EEG.chanlocs(sel_eeg(idx)).Z = template.chanpos(sel_template(idx), 3);
end
EEG = eeg_checkchanlocs(EEG);

EEG = pop_eegfiltnew(EEG, 'locutoff', 0.05, 'hicutoff', 100);
EEG = pop_reref(EEG, []);
data_rank = rank(double(EEG.data'));
n_components = min([10, max(1, data_rank), EEG.nbchan - 1]);
EEG = pop_runica(EEG, 'icatype', 'runica', 'extended', 1, 'interrupt', 'off', 'pca', n_components, 'maxsteps', 128);
EEG = iclabel(EEG);
classif = EEG.etc.ic_classification.ICLabel.classifications;
classes = string(EEG.etc.ic_classification.ICLabel.classes);
remove = false(size(classif,1),1);
removed_labels = strings(0,1);
for c = 1:size(classif,1)
    [prob, idx] = max(classif(c,:));
    label = classes(idx);
    if ~ismember(lower(label), ["brain","other"]) && prob >= 0.7
        remove(c) = true;
        removed_labels(end+1,1) = label; %#ok<AGROW>
    end
end
if any(remove)
    EEG = pop_subcomp(EEG, find(remove), 0);
end

trial_table = build_trial_table_strict(events, EEG.srate, EEG.pnts);
epoch_event_type = 'phase2_noise_epoch';
for k = 1:height(trial_table)
    EEG.event(end+1).latency = trial_table.NoiseSample(k) + 1; %#ok<AGROW>
    EEG.event(end).type = epoch_event_type;
    EEG.event(end).urevent = [];
end
EEG = eeg_checkset(EEG, 'eventconsistency');
EEGep = pop_epoch(EEG, {epoch_event_type}, [-1 5], 'epochinfo', 'yes');
EEGep = pop_rmbase(EEGep, [-1000 0]);

ptp = squeeze(max(EEGep.data, [], 2) - min(EEGep.data, [], 2));
bad_epoch = max(ptp, [], 1) > 150;
early_target = trial_table.HasTarget & trial_table.TargetLatencySec < 0.5;
keep_epoch = ~(bad_epoch(:) | early_target(:));
trial_table = trial_table(keep_epoch, :);
if ~any(keep_epoch)
    qc_summary = table( ...
        string(sid), EEG.nbchan, height(build_trial_table_strict(events, EEG.srate, EEG.pnts)), ...
        sum(early_target), sum(bad_epoch(:) & ~early_target(:)), 0, 0, 0, ...
        string(strjoin(cellstr(removed_labels), ",")), size(classif,1), sum(remove), ...
        string("No epochs survived automated early-target and bad-epoch rejection."), NaN, ...
        'VariableNames', {'Subject','ChannelsUsedForICAAndCSD','TrialsParsed','TrialsRejectedEarlyTarget', ...
        'TrialsRejectedBadEpoch','TrialsUsed','AuditoryTrialsUsed','VisualTrialsUsed','ICARemovedLabels', ...
        'ICAComponentsComputed','ICAComponentsRemoved','ExclusionReason','MeanFitR2'});
    out = struct('included', false, 'central_auditory', NaN, 'central_visual', NaN, ...
        'occipital_auditory', NaN, 'occipital_visual', NaN, 'qc_summary', qc_summary);
    writetable(qc_summary, fullfile(results_dir, sprintf('%s_phase2_strict_attention_roi_qc.csv', sid)));
    return
end
EEGep = pop_select(EEGep, 'trial', find(keep_epoch));

ft_data = eeglab_epochs_to_fieldtrip(EEGep, template);
cfg = [];
cfg.method = 'spline';
cfg.elec = ft_data.elec;
ft_csd = ft_scalpcurrentdensity(cfg, ft_data);

[roi_df, channel_df] = extract_trial_features_strict(ft_csd, trial_table);
aud_idx = roi_df.Attention == "Auditory";
vis_idx = roi_df.Attention == "Visual";

summary = table( ...
    ["Central";"Central";"Occipital";"Occipital"], ...
    ["Auditory";"Visual";"Auditory";"Visual"], ...
    [mean(roi_df.CentralResidual(aud_idx)); mean(roi_df.CentralResidual(vis_idx)); mean(roi_df.OccipitalResidual(aud_idx)); mean(roi_df.OccipitalResidual(vis_idx))], ...
    [sum(aud_idx); sum(vis_idx); sum(aud_idx); sum(vis_idx)], ...
    'VariableNames', {'ROI','Attention','MeanResidualExponent','TrialCount'});

qc_summary = table( ...
    string(sid), numel(ft_csd.label), height(build_trial_table_strict(events, EEG.srate, EEG.pnts)), ...
    sum(early_target), sum(bad_epoch(:) & ~early_target(:)), height(roi_df), sum(aud_idx), sum(vis_idx), ...
    string(strjoin(cellstr(removed_labels), ",")), size(classif,1), sum(remove), string(""), mean(channel_df.FitR2), ...
    'VariableNames', {'Subject','ChannelsUsedForICAAndCSD','TrialsParsed','TrialsRejectedEarlyTarget', ...
    'TrialsRejectedBadEpoch','TrialsUsed','AuditoryTrialsUsed','VisualTrialsUsed','ICARemovedLabels', ...
    'ICAComponentsComputed','ICAComponentsRemoved','ExclusionReason','MeanFitR2'});

out = struct();
out.included = true;
out.central_auditory = mean(roi_df.CentralResidual(aud_idx));
out.central_visual = mean(roi_df.CentralResidual(vis_idx));
out.occipital_auditory = mean(roi_df.OccipitalResidual(aud_idx));
out.occipital_visual = mean(roi_df.OccipitalResidual(vis_idx));
out.qc_summary = qc_summary;

writetable(summary, fullfile(results_dir, sprintf('%s_phase2_strict_attention_roi_summary.csv', sid)));
writetable(roi_df, fullfile(results_dir, sprintf('%s_phase2_strict_attention_roi_trial_table.csv', sid)));
writetable(channel_df, fullfile(results_dir, sprintf('%s_phase2_strict_attention_roi_channel_table.csv', sid)));
writetable(qc_summary, fullfile(results_dir, sprintf('%s_phase2_strict_attention_roi_qc.csv', sid)));
make_single_plot_strict(roi_df, sid, fullfile(results_dir, sprintf('%s_phase2_strict_attention_roi_plot.png', sid)));
end

function trials = build_trial_table_strict(events, srate, pnts)
aud = events(events.value == "Auditory noise onset", :);
blocks = events(events.value == "Auditory attention block" | events.value == "Visual attention block" | events.value == "Viusal attention block", :);
n = height(aud);
TrialNumber = (1:n)';
Attention = strings(n,1);
NoiseSample = zeros(n,1);
TargetSample = nan(n,1);
HasTarget = false(n,1);
TargetLatencySec = nan(n,1);
for k = 1:n
    onset = double(aud.sample(k));
    NoiseSample(k) = onset;
    next_noise = pnts;
    if k < n
        next_noise = double(aud.sample(k+1));
    end
    block_idx = find(double(blocks.sample) <= onset, 1, 'last');
    if isempty(block_idx)
        Attention(k) = "Unknown";
    else
        Attention(k) = classify_attention_strict(blocks.value(block_idx));
    end
    mask = events.sample > onset & events.sample < next_noise & (events.value == "Auditory target onset" | events.value == "Visual target onset");
    if any(mask)
        HasTarget(k) = true;
        TargetSample(k) = min(double(events.sample(mask)));
        TargetLatencySec(k) = (TargetSample(k) - onset) / srate;
    end
end
trials = table(TrialNumber, Attention, NoiseSample, TargetSample, HasTarget, TargetLatencySec);
trials = trials(trials.Attention ~= "Unknown", :);
end

function label = classify_attention_strict(value)
text = lower(string(value));
if contains(text, "auditory attention block")
    label = "Auditory";
elseif contains(text, "visual attention block") || contains(text, "viusal attention block")
    label = "Visual";
else
    label = "Unknown";
end
end

function ft_data = eeglab_epochs_to_fieldtrip(EEGep, template)
labels = string({EEGep.chanlocs.labels});
[sel1, sel2] = match_str(cellstr(labels), template.label);
ft_data = [];
ft_data.label = cellstr(labels(sel1));
ft_data.fsample = EEGep.srate;
ft_data.trial = cell(1, EEGep.trials);
ft_data.time = cell(1, EEGep.trials);
for t = 1:EEGep.trials
    ft_data.trial{t} = double(EEGep.data(sel1,:,t));
    ft_data.time{t} = double(EEGep.times) / 1000;
end
if EEGep.trials > 0
    ft_data.sampleinfo = [(1:EEGep.pnts:(EEGep.trials*EEGep.pnts))' (EEGep.pnts:EEGep.pnts:(EEGep.trials*EEGep.pnts))'];
end
ft_data.elec = [];
ft_data.elec.label = template.label(sel2);
ft_data.elec.chanpos = template.chanpos(sel2,:);
ft_data.elec.elecpos = template.elecpos(sel2,:);
ft_data.elec.unit = template.unit;
end

function [roi_df, channel_df] = extract_trial_features_strict(ft_csd, trial_table)
central = string({'FC1','FC2','Fz','C1','C2','Cz'});
occipital = string({'PO3','PO4','POz','O1','O2','Oz'});
labels = string(ft_csd.label);
n_trials = numel(ft_csd.trial);
rows = table();

for t = 1:n_trials
    data = ft_csd.trial{t};
    times = ft_csd.time{t};
    if trial_table.HasTarget(t)
        stop_t = min(trial_table.TargetLatencySec(t), times(end));
    else
        stop_t = min(4.0, times(end));
    end
    sample_mask = times >= 0.6 & times < stop_t;
    if sum(sample_mask) < round(0.2 * ft_csd.fsample)
        continue
    end
    trial_seg = data(:, sample_mask);
    ft_trial = [];
    ft_trial.label = ft_csd.label;
    ft_trial.fsample = ft_csd.fsample;
    ft_trial.trial = {trial_seg};
    ft_trial.time = {times(sample_mask)};
    ft_trial.sampleinfo = [1 size(trial_seg, 2)];
    cfg = [];
    cfg.method = 'mtmfft';
    cfg.taper = 'hanning';
    cfg.output = 'fooof';
    cfg.foilim = [3 55];
    cfg.pad = 'nextpow2';
    freq = ft_freqanalysis(cfg, ft_trial);
    for c = 1:numel(labels)
        exponent = freq.fooofparams(c).aperiodic_params(2);
        fitr2 = freq.fooofparams(c).r_squared;
        alpha = alpha_from_fooof_strict(freq, c);
        rows = [rows; table(trial_table.TrialNumber(t), trial_table.Attention(t), labels(c), exponent, alpha, fitr2, ...
            'VariableNames', {'TrialNumber','Attention','Channel','Exponent','AlphaPower','FitR2'})]; %#ok<AGROW>
    end
end

channel_df = rows;
channel_df.Residual = nan(height(channel_df), 1);
u = unique(channel_df.Channel);
for i = 1:numel(u)
    idx = channel_df.Channel == u(i);
    channel_df.Residual(idx) = residualize_strict(channel_df.Exponent(idx), channel_df.AlphaPower(idx), channel_df.TrialNumber(idx));
end

trial_ids = unique(channel_df.TrialNumber);
roi_rows = table();
for i = 1:numel(trial_ids)
    idx = channel_df.TrialNumber == trial_ids(i);
    grp = channel_df(idx, :);
    roi_rows = [roi_rows; table(trial_ids(i), grp.Attention(1), ...
        mean(grp.Residual(grp.Channel == central(1) | grp.Channel == central(2) | grp.Channel == central(3) | grp.Channel == central(4) | grp.Channel == central(5) | grp.Channel == central(6))), ...
        mean(grp.Residual(grp.Channel == occipital(1) | grp.Channel == occipital(2) | grp.Channel == occipital(3) | grp.Channel == occipital(4) | grp.Channel == occipital(5) | grp.Channel == occipital(6))), ...
        'VariableNames', {'TrialNumber','Attention','CentralResidual','OccipitalResidual'})]; %#ok<AGROW>
end
roi_df = roi_rows;
end

function alpha = alpha_from_fooof_strict(freq, chan)
alpha = NaN;
if ~isempty(freq.fooofparams(chan).peak_params)
    peaks = freq.fooofparams(chan).peak_params;
    if size(peaks,2) >= 2
        mask = peaks(:,1) >= 8 & peaks(:,1) <= 12;
        if any(mask)
            alpha = max(peaks(mask,2));
        end
    end
end
if isnan(alpha)
    f = freq.freq;
    mask = f >= 8 & f <= 12;
    alpha = mean(freq.fooofparams(chan).power_spectrum(mask));
end
end

function resid = residualize_strict(y, alpha, trial_num)
trial_z = standardize_vector(double(trial_num(:)));
X = [ones(numel(y),1), alpha(:), trial_z];
b = X \ y(:);
resid = y(:) - X * b;
end

function z = standardize_vector(x)
x = double(x(:));
mu = mean(x, 'omitnan');
sigma = std(x, 0, 'omitnan');
if ~isfinite(sigma) || sigma == 0
    z = zeros(size(x));
else
    z = (x - mu) ./ sigma;
end
end

function anova_tbl = compute_pilot_anova_strict(results)
contrast = results.InteractionContrast;
n = numel(contrast);
df1 = 1;
df2 = n - 1;
if n < 2
    anova_tbl = table("ROI x Attention", n, df1, df2, NaN, NaN, NaN, NaN, NaN, ...
        'VariableNames', {'Effect','SubjectsUsed','DF1','DF2','MeanInteractionContrast','TValue','FValue','PValue','PartialEtaSquared'});
    return
end
mu = mean(contrast);
sd = std(contrast, 0, 1);
se = sd / sqrt(n);
tval = mu / se;
Fval = tval ^ 2;
z = (df1 * Fval) / (df1 * Fval + df2);
pval = 1 - betainc(z, df1 / 2, df2 / 2);
eta_p2 = (df1 * Fval) / (df1 * Fval + df2);
anova_tbl = table("ROI x Attention", n, df1, df2, mu, tval, Fval, pval, eta_p2, ...
    'VariableNames', {'Effect','SubjectsUsed','DF1','DF2','MeanInteractionContrast','TValue','FValue','PValue','PartialEtaSquared'});
end

function make_single_plot_strict(roi_df, sid, out_file)
f = figure('Visible','off','Color','w','Position',[100 100 900 700]);
hold on
central_color = [0.76 0.31 0.74];
occipital_color = [0.39 0.79 0.77];
aud_c = roi_df.CentralResidual(roi_df.Attention == "Auditory");
vis_c = roi_df.CentralResidual(roi_df.Attention == "Visual");
aud_o = roi_df.OccipitalResidual(roi_df.Attention == "Auditory");
vis_o = roi_df.OccipitalResidual(roi_df.Attention == "Visual");
rng(1);
scatter(1 - 0.08 + 0.05 * randn(size(aud_c)), aud_c, 70, central_color, 'filled', 'MarkerFaceAlpha', 0.35);
scatter(2 - 0.08 + 0.05 * randn(size(vis_c)), vis_c, 70, central_color, 'filled', 'MarkerFaceAlpha', 0.35);
scatter(1 + 0.08 + 0.05 * randn(size(aud_o)), aud_o, 70, occipital_color, 'filled', 'MarkerFaceAlpha', 0.35);
scatter(2 + 0.08 + 0.05 * randn(size(vis_o)), vis_o, 70, occipital_color, 'filled', 'MarkerFaceAlpha', 0.35);
plot([0.92 1.92], [mean(aud_c) mean(vis_c)], '-', 'Color', central_color, 'LineWidth', 3);
plot([1.08 2.08], [mean(aud_o) mean(vis_o)], '-', 'Color', occipital_color, 'LineWidth', 3);
xlim([0.5 2.5]); xticks([1 2]); xticklabels({'Auditory','Visual'});
ylabel('Residualized EEG spectral exponent');
title(sprintf('%s strict Phase 2 reconstruction', sid));
box off
exportgraphics(f, out_file, 'Resolution', 200);
close(f);
end

function make_group_plot_strict(results, out_file)
f = figure('Visible','off','Color','w','Position',[100 100 900 700]);
hold on
central_color = [0.76 0.31 0.74];
occipital_color = [0.39 0.79 0.77];
central_line = 0.55 * central_color + 0.45 * [1 1 1];
occipital_line = 0.55 * occipital_color + 0.45 * [1 1 1];
for i = 1:height(results)
    plot([1 2], [results.CentralAuditory(i), results.CentralVisual(i)], '-', 'Color', central_line, 'LineWidth', 2);
    plot([1 2], [results.OccipitalAuditory(i), results.OccipitalVisual(i)], '-', 'Color', occipital_line, 'LineWidth', 2);
    scatter([1 2], [results.CentralAuditory(i), results.CentralVisual(i)], 90, central_color, 'filled', 'MarkerFaceAlpha', 0.6);
    scatter([1 2], [results.OccipitalAuditory(i), results.OccipitalVisual(i)], 90, occipital_color, 'filled', 'MarkerFaceAlpha', 0.6);
end
plot([1 2], [mean(results.CentralAuditory), mean(results.CentralVisual)], 'k-', 'LineWidth', 4);
plot([1 2], [mean(results.OccipitalAuditory), mean(results.OccipitalVisual)], 'k-', 'LineWidth', 4);
xlim([0.8 2.2]); xticks([1 2]); xticklabels({'Auditory','Visual'});
ylabel('Residualized EEG spectral exponent');
title(sprintf('Strict Phase 2 Figure 3B reconstruction (n = %d)', height(results)));
box off
exportgraphics(f, out_file, 'Resolution', 200);
close(f);
end
