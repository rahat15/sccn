function out = attention_roi_subject_summary(subject_dir, results_dir)
% ATTENTION_ROI_SUBJECT_SUMMARY
% Compute a descriptive attention-ROI spectral exponent summary for one subject folder.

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

central_labels = {'FC1','FC2','Fz','C1','C2','Cz'};
occipital_labels = {'PO3','PO4','POz','O1','O2','Oz'};

central_idx = find_roi_indices(S.chanlocs, central_labels);
occipital_idx = find_roi_indices(S.chanlocs, occipital_labels);
assert(~isempty(central_idx), 'Central ROI channels not found for %s.', sid);
assert(~isempty(occipital_idx), 'Occipital ROI channels not found for %s.', sid);

block_mask = strcmpi(string(events.value), "Auditory attention block") | ...
             strcmpi(string(events.value), "Visual attention block") | ...
             strcmpi(string(events.value), "Viusal attention block");
blocks = events(block_mask, {'sample','value'});
blocks.value = string(blocks.value);
blocks = unique(blocks, 'rows', 'stable');

win_start = round(0.6 * S.srate);
win_end = round(3.2 * S.srate);

n_epochs = height(blocks);
epoch_num = zeros(n_epochs, 1);
attention = strings(n_epochs, 1);
central_slope = nan(n_epochs, 1);
occipital_slope = nan(n_epochs, 1);
central_alpha = nan(n_epochs, 1);
occipital_alpha = nan(n_epochs, 1);

for k = 1:n_epochs
    epoch_num(k) = k;
    attention(k) = classify_attention(blocks.value(k));
    block_sample = double(blocks.sample(k)) + 1;
    win_abs_start = block_sample + win_start;
    win_abs_stop = block_sample + win_end;

    if win_abs_start < 1 || win_abs_stop > S.pnts
        continue
    end

    central_ts = squeeze(mean(double(S.data(central_idx, win_abs_start:win_abs_stop)), 1));
    occipital_ts = squeeze(mean(double(S.data(occipital_idx, win_abs_start:win_abs_stop)), 1));
    [central_slope(k), central_alpha(k)] = slope_and_alpha(central_ts, S.srate);
    [occipital_slope(k), occipital_alpha(k)] = slope_and_alpha(occipital_ts, S.srate);
end

epoch_table = table(epoch_num, attention, central_slope, occipital_slope, central_alpha, occipital_alpha, ...
    'VariableNames', {'Epoch','Attention','CentralSlope','OccipitalSlope','CentralAlpha','OccipitalAlpha'});
epoch_table = epoch_table(~strcmp(epoch_table.Attention, "Unknown"), :);
epoch_table = rmmissing(epoch_table);
assert(height(epoch_table) >= 4, 'Too few valid block epochs after processing for %s.', sid);

epoch_table.CentralResid = residualize(epoch_table.CentralSlope, epoch_table.CentralAlpha, epoch_table.Epoch);
epoch_table.OccipitalResid = residualize(epoch_table.OccipitalSlope, epoch_table.OccipitalAlpha, epoch_table.Epoch);

aud_idx = epoch_table.Attention == "Auditory";
vis_idx = epoch_table.Attention == "Visual";
assert(any(aud_idx) && any(vis_idx), 'Subject %s lacks both attention conditions.', sid);

summary = table( ...
    ["Central"; "Central"; "Occipital"; "Occipital"], ...
    ["Auditory"; "Visual"; "Auditory"; "Visual"], ...
    [mean(epoch_table.CentralResid(aud_idx)); mean(epoch_table.CentralResid(vis_idx)); mean(epoch_table.OccipitalResid(aud_idx)); mean(epoch_table.OccipitalResid(vis_idx))], ...
    [sum(aud_idx); sum(vis_idx); sum(aud_idx); sum(vis_idx)], ...
    'VariableNames', {'ROI','Attention','MeanResidualExponent','EpochCount'});

out = struct();
out.subject = string(sid);
out.summary = summary;
out.epoch_table = epoch_table;
out.central_auditory = mean(epoch_table.CentralResid(aud_idx));
out.central_visual = mean(epoch_table.CentralResid(vis_idx));
out.occipital_auditory = mean(epoch_table.OccipitalResid(aud_idx));
out.occipital_visual = mean(epoch_table.OccipitalResid(vis_idx));
out.central_delta = out.central_visual - out.central_auditory;
out.occipital_delta = out.occipital_visual - out.occipital_auditory;
out.interaction_contrast = out.occipital_delta - out.central_delta;

if ~isempty(results_dir)
    if exist(results_dir, 'dir') ~= 7
        mkdir(results_dir);
    end
    out.summary_file = fullfile(results_dir, sprintf('%s_attention_roi_summary.csv', sid));
    out.detail_file = fullfile(results_dir, sprintf('%s_attention_roi_epoch_table.csv', sid));
    out.fig_file = fullfile(results_dir, sprintf('%s_attention_roi_plot.png', sid));
    writetable(summary, out.summary_file);
    writetable(epoch_table, out.detail_file);
    make_single_plot(epoch_table, sid, out.fig_file);
else
    out.summary_file = "";
    out.detail_file = "";
    out.fig_file = "";
end
end

function idx = find_roi_indices(chanlocs, labels)
all_labels = string({chanlocs.labels});
idx = [];
for i = 1:numel(labels)
    hit = find(strcmpi(all_labels, labels{i}));
    idx = [idx; hit(:)]; %#ok<AGROW>
end
idx = unique(idx);
end

function label = classify_attention(eventtype)
values = lower(string(eventtype));
if any(contains(values, "auditory attention block"))
    label = "Auditory";
elseif any(contains(values, "visual attention block")) || any(contains(values, "viusal attention block"))
    label = "Visual";
else
    label = "Unknown";
end
end

function [slope, alpha_power] = slope_and_alpha(x, fs)
x = x(:);
x = detrend(x, 'linear');
if numel(x) < 64
    slope = NaN;
    alpha_power = NaN;
    return
end

nperseg = min(512, max(64, floor(numel(x) / 2)));
noverlap = floor(nperseg / 2);
[pxx, f] = simple_welch(x, fs, nperseg, noverlap);

fit_mask = f >= 3 & f <= 55;
alpha_mask = f >= 8 & f <= 12;
lf = log10(f(fit_mask));
lp = log10(max(pxx(fit_mask), realmin));
p = polyfit(lf, lp, 1);
slope = p(1);
alpha_power = mean(log10(max(pxx(alpha_mask), realmin)));
end

function [pxx, f] = simple_welch(x, fs, nperseg, noverlap)
x = x(:);
step = nperseg - noverlap;
starts = 1:step:(numel(x) - nperseg + 1);
if isempty(starts)
    starts = 1;
    nperseg = numel(x);
end

win = 0.5 - 0.5 * cos(2 * pi * (0:nperseg-1)' / (nperseg - 1));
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

function resid = residualize(y, alpha, trial_num)
trial_z = basic_zscore(double(trial_num(:)));
X = [ones(numel(y), 1), alpha(:), trial_z];
b = X \ y(:);
resid = y(:) - X * b;
end

function z = basic_zscore(x)
x = x(:);
mu = mean(x);
sd = std(x);
if sd == 0 || isnan(sd)
    z = zeros(size(x));
else
    z = (x - mu) / sd;
end
end

function make_single_plot(epoch_table, sid, out_file)
f = figure('Visible', 'off', 'Color', 'w', 'Position', [100 100 900 700]);
hold on

central_color = [0.76 0.31 0.74];
occipital_color = [0.39 0.79 0.77];
aud_x = 1;
vis_x = 2;
jitter_scale = 0.06;

aud_c = epoch_table.CentralResid(epoch_table.Attention == "Auditory");
vis_c = epoch_table.CentralResid(epoch_table.Attention == "Visual");
aud_o = epoch_table.OccipitalResid(epoch_table.Attention == "Auditory");
vis_o = epoch_table.OccipitalResid(epoch_table.Attention == "Visual");

rng(1);
scatter(aud_x - 0.08 + jitter_scale * randn(size(aud_c)), aud_c, 120, central_color, 'filled', 'MarkerFaceAlpha', 0.45, 'MarkerEdgeAlpha', 0.2);
scatter(vis_x - 0.08 + jitter_scale * randn(size(vis_c)), vis_c, 120, central_color, 'filled', 'MarkerFaceAlpha', 0.45, 'MarkerEdgeAlpha', 0.2);
scatter(aud_x + 0.08 + jitter_scale * randn(size(aud_o)), aud_o, 120, occipital_color, 'filled', 'MarkerFaceAlpha', 0.45, 'MarkerEdgeAlpha', 0.2);
scatter(vis_x + 0.08 + jitter_scale * randn(size(vis_o)), vis_o, 120, occipital_color, 'filled', 'MarkerFaceAlpha', 0.45, 'MarkerEdgeAlpha', 0.2);

plot([aud_x - 0.08, vis_x - 0.08], [mean(aud_c), mean(vis_c)], '-', 'Color', central_color, 'LineWidth', 3);
plot([aud_x + 0.08, vis_x + 0.08], [mean(aud_o), mean(vis_o)], '-', 'Color', occipital_color, 'LineWidth', 3);

plot([aud_x - 0.18, aud_x + 0.02], [mean(aud_c), mean(aud_c)], 'k-', 'LineWidth', 4);
plot([vis_x - 0.18, vis_x + 0.02], [mean(vis_c), mean(vis_c)], 'k-', 'LineWidth', 4);
plot([aud_x - 0.02, aud_x + 0.18], [mean(aud_o), mean(aud_o)], 'k-', 'LineWidth', 4);
plot([vis_x - 0.02, vis_x + 0.18], [mean(vis_o), mean(vis_o)], 'k-', 'LineWidth', 4);

xlim([0.5 2.5]);
xticks([1 2]);
xticklabels({'Auditory', 'Visual'});
ylabel('Residualized EEG spectral exponent (proxy)');
title(sprintf('%s attention-ROI spectral exponent summary', sid));
legend({'Central epochs', 'Central epochs', 'Occipital epochs', 'Occipital epochs', 'Central mean', 'Occipital mean'}, 'Location', 'best');
set(gca, 'FontSize', 14, 'LineWidth', 1.2);
box off

exportgraphics(f, out_file, 'Resolution', 200);
close(f);
end
