function out = attention_roi_phase2_subject_summary(subject_dir, results_dir)
% ATTENTION_ROI_PHASE2_SUBJECT_SUMMARY
% Best-available paper-faithful Figure 3B reconstruction for one subject.

if nargin < 2
    results_dir = '';
end

[~, sid] = fileparts(subject_dir);
set_file = fullfile(subject_dir, sprintf('%s_task-MAVIS_eeg.set', sid));
events_file = fullfile(subject_dir, sprintf('%s_task-MAVIS_events.tsv', sid));

assert(exist(set_file, 'file') == 2, 'Missing EEG file %s', set_file);
assert(exist(events_file, 'file') == 2, 'Missing events file %s', events_file);

S = load('-mat', set_file, 'data', 'chanlocs', 'srate', 'pnts');
events = readtable(events_file, 'FileType', 'text', 'Delimiter', '\t');
events = unique(events(:, {'sample', 'value'}), 'rows', 'stable');
events.value = string(events.value);
events = sortrows(events, 'sample');

central_labels = {'FC1','FC2','Fz','C1','C2','Cz'};
occipital_labels = {'PO3','PO4','POz','O1','O2','Oz'};
central_idx = find_roi_indices(chanlocs_to_labels(S.chanlocs), central_labels);
occipital_idx = find_roi_indices(chanlocs_to_labels(S.chanlocs), occipital_labels);

trials = build_trial_table(events, S.srate, S.pnts);
assert(~isempty(trials), 'No analyzable trials found for %s.', sid);

n_trials = height(trials);
central_exp = nan(n_trials, 1);
occipital_exp = nan(n_trials, 1);
central_alpha = nan(n_trials, 1);
occipital_alpha = nan(n_trials, 1);
central_r2 = nan(n_trials, 1);
occipital_r2 = nan(n_trials, 1);
auditory_stimulus_exponent = nan(n_trials, 1);
visual_stimulus_exponent = nan(n_trials, 1);
stimulus_covariates_available = false(n_trials, 1);

for k = 1:n_trials
    start_idx = trials.WindowStartSample(k);
    stop_idx = trials.WindowStopSample(k);
    if stop_idx > S.pnts || start_idx < 1 || stop_idx <= start_idx
        continue
    end

    central_ts = mean(double(S.data(central_idx, start_idx:stop_idx)), 1);
    occipital_ts = mean(double(S.data(occipital_idx, start_idx:stop_idx)), 1);
    [central_exp(k), central_alpha(k), central_r2(k)] = estimate_aperiodic_features(central_ts, S.srate);
    [occipital_exp(k), occipital_alpha(k), occipital_r2(k)] = estimate_aperiodic_features(occipital_ts, S.srate);
end

trial_table = trials;
trial_table.CentralExponent = central_exp;
trial_table.OccipitalExponent = occipital_exp;
trial_table.CentralAlpha = central_alpha;
trial_table.OccipitalAlpha = occipital_alpha;
trial_table.CentralFitR2 = central_r2;
trial_table.OccipitalFitR2 = occipital_r2;
trial_table.AuditoryStimulusExponent = auditory_stimulus_exponent;
trial_table.VisualStimulusExponent = visual_stimulus_exponent;
trial_table.StimulusCovariatesAvailable = stimulus_covariates_available;

trial_table = trial_table(~isnan(trial_table.CentralExponent) & ~isnan(trial_table.OccipitalExponent), :);
assert(height(trial_table) >= 4, 'Too few valid trials after spectral estimation for %s.', sid);

trial_table.CentralResidual = residualize_phase2( ...
    trial_table.CentralExponent, trial_table.CentralAlpha, trial_table.TrialNumber, ...
    trial_table.AuditoryStimulusExponent, trial_table.VisualStimulusExponent, trial_table.StimulusCovariatesAvailable);
trial_table.OccipitalResidual = residualize_phase2( ...
    trial_table.OccipitalExponent, trial_table.OccipitalAlpha, trial_table.TrialNumber, ...
    trial_table.AuditoryStimulusExponent, trial_table.VisualStimulusExponent, trial_table.StimulusCovariatesAvailable);

aud_idx = trial_table.Attention == "Auditory";
vis_idx = trial_table.Attention == "Visual";
assert(any(aud_idx) && any(vis_idx), 'Subject %s lacks both attention conditions.', sid);

summary = table( ...
    ["Central"; "Central"; "Occipital"; "Occipital"], ...
    ["Auditory"; "Visual"; "Auditory"; "Visual"], ...
    [mean(trial_table.CentralResidual(aud_idx)); mean(trial_table.CentralResidual(vis_idx)); mean(trial_table.OccipitalResidual(aud_idx)); mean(trial_table.OccipitalResidual(vis_idx))], ...
    [sum(aud_idx); sum(vis_idx); sum(aud_idx); sum(vis_idx)], ...
    'VariableNames', {'ROI','Attention','MeanResidualExponent','TrialCount'});

qc_summary = table( ...
    string(sid), height(trials), height(trial_table), sum(trials.HasTarget), sum(~trials.HasTarget), ...
    mean(trial_table.WindowLengthSeconds), mean(trial_table.CentralFitR2), mean(trial_table.OccipitalFitR2), ...
    any(trial_table.StimulusCovariatesAvailable), ...
    'VariableNames', {'Subject','TrialsParsed','TrialsUsed','TargetTrials','NoTargetTrials', ...
    'MeanWindowLengthSeconds','MeanCentralFitR2','MeanOccipitalFitR2','StimulusCovariatesAvailable'});

out = struct();
out.subject = string(sid);
out.summary = summary;
out.trial_table = trial_table;
out.qc_summary = qc_summary;
out.central_auditory = mean(trial_table.CentralResidual(aud_idx));
out.central_visual = mean(trial_table.CentralResidual(vis_idx));
out.occipital_auditory = mean(trial_table.OccipitalResidual(aud_idx));
out.occipital_visual = mean(trial_table.OccipitalResidual(vis_idx));
out.central_delta = out.central_visual - out.central_auditory;
out.occipital_delta = out.occipital_visual - out.occipital_auditory;
out.interaction_contrast = out.occipital_delta - out.central_delta;

if ~isempty(results_dir)
    if exist(results_dir, 'dir') ~= 7
        mkdir(results_dir);
    end
    out.summary_file = fullfile(results_dir, sprintf('%s_phase2_attention_roi_summary.csv', sid));
    out.detail_file = fullfile(results_dir, sprintf('%s_phase2_attention_roi_trial_table.csv', sid));
    out.qc_file = fullfile(results_dir, sprintf('%s_phase2_attention_roi_qc.csv', sid));
    out.fig_file = fullfile(results_dir, sprintf('%s_phase2_attention_roi_plot.png', sid));
    writetable(summary, out.summary_file);
    writetable(trial_table, out.detail_file);
    writetable(qc_summary, out.qc_file);
    make_single_plot_phase2(trial_table, sid, out.fig_file);
else
    out.summary_file = "";
    out.detail_file = "";
    out.qc_file = "";
    out.fig_file = "";
end
end

function labels = chanlocs_to_labels(chanlocs)
labels = strings(numel(chanlocs), 1);
for i = 1:numel(chanlocs)
    labels(i) = string(chanlocs(i).labels);
end
end

function idx = find_roi_indices(all_labels, roi_labels)
idx = [];
for i = 1:numel(roi_labels)
    hit = find(strcmpi(all_labels, roi_labels{i}));
    idx = [idx; hit(:)]; %#ok<AGROW>
end
idx = unique(idx);
end

function trials = build_trial_table(events, fs, pnts)
auditory_noise = events(events.value == "Auditory noise onset", :);
blocks = events(events.value == "Auditory attention block" | events.value == "Visual attention block" | events.value == "Viusal attention block", :);

n = height(auditory_noise);
trial_number = zeros(n, 1);
attention = strings(n, 1);
noise_sample = zeros(n, 1);
next_noise_sample = nan(n, 1);
target_sample = nan(n, 1);
has_target = false(n, 1);
window_start_sample = zeros(n, 1);
window_stop_sample = zeros(n, 1);
window_length_seconds = zeros(n, 1);

for k = 1:n
    onset = double(auditory_noise.sample(k)) + 1;
    trial_number(k) = k;
    noise_sample(k) = onset;
    if k < n
        next_noise = double(auditory_noise.sample(k+1)) + 1;
        next_noise_sample(k) = next_noise;
    else
        next_noise = pnts + 1;
    end

    block_idx = find(double(blocks.sample) <= onset, 1, 'last');
    if isempty(block_idx)
        attention(k) = "Unknown";
    else
        attention(k) = classify_attention(blocks.value(block_idx));
    end

    target_candidates = events.sample(events.sample > onset & events.sample < next_noise & ...
        (events.value == "Auditory target onset" | events.value == "Visual target onset"));
    if ~isempty(target_candidates)
        has_target(k) = true;
        target_sample(k) = double(min(target_candidates)) + 1;
    end

    analysis_start = onset + round(0.6 * fs);
    if has_target(k)
        analysis_stop = target_sample(k) - 1;
    else
        analysis_stop = min(onset + round(4.0 * fs), next_noise - 1);
    end

    window_start_sample(k) = analysis_start;
    window_stop_sample(k) = analysis_stop;
    window_length_seconds(k) = max(0, analysis_stop - analysis_start + 1) / fs;
end

trials = table(trial_number, attention, noise_sample, next_noise_sample, target_sample, has_target, ...
    window_start_sample, window_stop_sample, window_length_seconds, ...
    'VariableNames', {'TrialNumber','Attention','NoiseSample','NextNoiseSample','TargetSample', ...
    'HasTarget','WindowStartSample','WindowStopSample','WindowLengthSeconds'});
trials = trials(trials.Attention ~= "Unknown" & trials.WindowStopSample > trials.WindowStartSample, :);
end

function label = classify_attention(event_value)
text = lower(string(event_value));
if contains(text, "auditory attention block")
    label = "Auditory";
elseif contains(text, "visual attention block") || contains(text, "viusal attention block")
    label = "Visual";
else
    label = "Unknown";
end
end

function [aperiodic_slope, alpha_proxy, fit_r2] = estimate_aperiodic_features(x, fs)
x = double(x(:));
if numel(x) < 128
    aperiodic_slope = NaN;
    alpha_proxy = NaN;
    fit_r2 = NaN;
    return
end

x = detrend(x, 'linear');
mirrored = [flipud(x); x; flipud(x)];
nperseg = min(1024, max(256, floor(numel(mirrored) / 3)));
noverlap = floor(nperseg / 2);
[pxx, f] = simple_welch_phase2(mirrored, fs, nperseg, noverlap);

fit_mask = f >= 3 & f <= 55;
alpha_mask = f >= 8 & f <= 12;
if sum(fit_mask) < 10 || ~any(alpha_mask)
    aperiodic_slope = NaN;
    alpha_proxy = NaN;
    fit_r2 = NaN;
    return
end

log_freq = log10(f(fit_mask));
log_power = log10(max(pxx(fit_mask), realmin));
coef0 = polyfit(log_freq, log_power, 1);
resid0 = log_power - polyval(coef0, log_freq);
keep_mask = resid0 <= quantile(resid0, 0.8);
if sum(keep_mask) < 5
    keep_mask = true(size(resid0));
end
coef = polyfit(log_freq(keep_mask), log_power(keep_mask), 1);
fit_line = polyval(coef, log_freq);
ss_res = sum((log_power - fit_line) .^ 2);
ss_tot = sum((log_power - mean(log_power)) .^ 2);
fit_r2 = 1 - ss_res / max(ss_tot, realmin);
aperiodic_slope = coef(1);

alpha_log_power = log10(max(pxx(alpha_mask), realmin));
alpha_fit = polyval(coef, log10(f(alpha_mask)));
alpha_resid = alpha_log_power - alpha_fit;
alpha_proxy = max(alpha_resid);
if ~isfinite(alpha_proxy)
    alpha_proxy = mean(alpha_log_power);
end
end

function [pxx, f] = simple_welch_phase2(x, fs, nperseg, noverlap)
x = x(:);
step = nperseg - noverlap;
starts = 1:step:(numel(x) - nperseg + 1);
if isempty(starts)
    starts = 1;
    nperseg = numel(x);
end
win = 0.5 - 0.5 * cos(2 * pi * (0:nperseg-1)' / max(nperseg - 1, 1));
win_power = sum(win .^ 2);
nfft = 2 ^ nextpow2(nperseg);
accum = zeros(nfft/2 + 1, 1);
for i = 1:numel(starts)
    idx = starts(i):(starts(i) + nperseg - 1);
    seg = x(idx) .* win;
    X = fft(seg, nfft);
    P2 = (abs(X) .^ 2) / (fs * win_power);
    P1 = P2(1:nfft/2 + 1);
    if nfft > 2
        P1(2:end-1) = 2 * P1(2:end-1);
    end
    accum = accum + P1;
end
pxx = accum / numel(starts);
f = (0:(nfft/2))' * (fs / nfft);
end

function resid = residualize_phase2(y, alpha, trial_num, auditory_stim, visual_stim, stim_available)
y = y(:);
alpha = alpha(:);
trial_z = basic_zscore_phase2(double(trial_num(:)));
if any(stim_available)
    aud = auditory_stim(:);
    vis = visual_stim(:);
    valid = ~isnan(aud) & ~isnan(vis);
    if any(valid)
        aud(~valid) = mean(aud(valid));
        vis(~valid) = mean(vis(valid));
        X = [ones(numel(y), 1), aud, vis, alpha, trial_z];
    else
        X = [ones(numel(y), 1), alpha, trial_z];
    end
else
    X = [ones(numel(y), 1), alpha, trial_z];
end
b = X \ y;
resid = y - X * b;
end

function z = basic_zscore_phase2(x)
x = x(:);
mu = mean(x);
sd = std(x);
if sd == 0 || isnan(sd)
    z = zeros(size(x));
else
    z = (x - mu) / sd;
end
end

function make_single_plot_phase2(trial_table, sid, out_file)
f = figure('Visible', 'off', 'Color', 'w', 'Position', [100 100 900 700]);
hold on
central_color = [0.76 0.31 0.74];
occipital_color = [0.39 0.79 0.77];
aud_c = trial_table.CentralResidual(trial_table.Attention == "Auditory");
vis_c = trial_table.CentralResidual(trial_table.Attention == "Visual");
aud_o = trial_table.OccipitalResidual(trial_table.Attention == "Auditory");
vis_o = trial_table.OccipitalResidual(trial_table.Attention == "Visual");
rng(1);
scatter(1 - 0.08 + 0.05 * randn(size(aud_c)), aud_c, 70, central_color, 'filled', 'MarkerFaceAlpha', 0.35, 'MarkerEdgeAlpha', 0.2);
scatter(2 - 0.08 + 0.05 * randn(size(vis_c)), vis_c, 70, central_color, 'filled', 'MarkerFaceAlpha', 0.35, 'MarkerEdgeAlpha', 0.2);
scatter(1 + 0.08 + 0.05 * randn(size(aud_o)), aud_o, 70, occipital_color, 'filled', 'MarkerFaceAlpha', 0.35, 'MarkerEdgeAlpha', 0.2);
scatter(2 + 0.08 + 0.05 * randn(size(vis_o)), vis_o, 70, occipital_color, 'filled', 'MarkerFaceAlpha', 0.35, 'MarkerEdgeAlpha', 0.2);
plot([0.92 1.92], [mean(aud_c) mean(vis_c)], '-', 'Color', central_color, 'LineWidth', 3);
plot([1.08 2.08], [mean(aud_o) mean(vis_o)], '-', 'Color', occipital_color, 'LineWidth', 3);
xlim([0.5 2.5]);
xticks([1 2]);
xticklabels({'Auditory', 'Visual'});
ylabel('Residualized EEG spectral exponent (Phase 2)');
title(sprintf('%s paper-faithful Figure 3B reconstruction', sid));
set(gca, 'FontSize', 14, 'LineWidth', 1.2);
box off
exportgraphics(f, out_file, 'Resolution', 200);
close(f);
end
