function out = run_attention_roi_phase2_subset(dataset_dir, subject_ids, results_dir)
% RUN_ATTENTION_ROI_PHASE2_SUBSET
% Best-available paper-faithful Phase 2 Figure 3B reconstruction.

if nargin < 1 || isempty(dataset_dir)
    dataset_dir = fullfile(pwd, 'data');
end
if isstring(dataset_dir)
    dataset_dir = char(dataset_dir);
end

if nargin < 2 || isempty(subject_ids)
    subject_ids = {'sub-1','sub-3','sub-5'};
end
if isstring(subject_ids)
    subject_ids = cellstr(subject_ids);
end

if nargin < 3 || isempty(results_dir)
    results_dir = fullfile(fileparts(mfilename('fullpath')), '..', 'results', 'matlab');
end
if isstring(results_dir)
    results_dir = char(results_dir);
end

if exist(results_dir, 'dir') ~= 7
    mkdir(results_dir);
end

results = table('Size', [0 5], ...
    'VariableTypes', {'string','double','double','double','double'}, ...
    'VariableNames', {'Subject','CentralAuditory','CentralVisual','OccipitalAuditory','OccipitalVisual'});
qc_rows = table('Size', [0 9], ...
    'VariableTypes', {'string','double','double','double','double','double','double','double','logical'}, ...
    'VariableNames', {'Subject','TrialsParsed','TrialsUsed','TargetTrials','NoTargetTrials', ...
    'MeanWindowLengthSeconds','MeanCentralFitR2','MeanOccipitalFitR2','StimulusCovariatesAvailable'});

missing_subjects = strings(0, 1);
for i = 1:numel(subject_ids)
    sid = char(subject_ids{i});
    try
        subj = attention_roi_phase2_subject_summary(fullfile(dataset_dir, sid), results_dir);
        results = [results; {string(sid), subj.central_auditory, subj.central_visual, subj.occipital_auditory, subj.occipital_visual}]; %#ok<AGROW>
        qc_rows = [qc_rows; subj.qc_summary]; %#ok<AGROW>
    catch ME
        warning('Skipping %s: %s', sid, ME.message);
        missing_subjects(end+1,1) = string(sid); %#ok<AGROW>
    end
end

if isempty(results)
    error('No requested subjects were available.');
end

results.CentralDelta = results.CentralVisual - results.CentralAuditory;
results.OccipitalDelta = results.OccipitalVisual - results.OccipitalAuditory;
results.InteractionContrast = results.OccipitalDelta - results.CentralDelta;

group_summary = table( ...
    mean(results.CentralAuditory), mean(results.CentralVisual), ...
    mean(results.OccipitalAuditory), mean(results.OccipitalVisual), ...
    mean(results.CentralDelta), mean(results.OccipitalDelta), ...
    mean(results.InteractionContrast), height(results), any(qc_rows.StimulusCovariatesAvailable), ...
    'VariableNames', {'MeanCentralAuditory','MeanCentralVisual', ...
    'MeanOccipitalAuditory','MeanOccipitalVisual','MeanCentralDelta','MeanOccipitalDelta', ...
    'MeanInteractionContrast','SubjectsUsed','StimulusCovariatesAvailable'});

pilot_anova = compute_pilot_anova_phase2(results);

results_file = fullfile(results_dir, 'phase2_attention_roi_subject_results.csv');
group_file = fullfile(results_dir, 'phase2_attention_roi_group_summary.csv');
anova_file = fullfile(results_dir, 'phase2_attention_roi_pilot_anova.csv');
qc_file = fullfile(results_dir, 'phase2_attention_roi_qc_summary.csv');
plot_file = fullfile(results_dir, 'phase2_attention_roi_group_plot.png');

writetable(results, results_file);
writetable(group_summary, group_file);
writetable(pilot_anova, anova_file);
writetable(qc_rows, qc_file);
make_subset_plot_phase2(results, plot_file);

out = struct();
out.results = results;
out.group_summary = group_summary;
out.pilot_anova = pilot_anova;
out.qc_summary = qc_rows;
out.results_file = results_file;
out.group_file = group_file;
out.anova_file = anova_file;
out.qc_file = qc_file;
out.plot_file = plot_file;
out.missing_subjects = missing_subjects;

fprintf('\nPhase 2 attention-ROI spectral exponent summary\n');
disp(results);
disp(group_summary);
disp(pilot_anova);
disp(qc_rows);
fprintf('Saved subject results: %s\n', results_file);
fprintf('Saved group summary:   %s\n', group_file);
fprintf('Saved group plot:      %s\n', plot_file);
fprintf('Saved pilot ANOVA:     %s\n', anova_file);
fprintf('Saved QC summary:      %s\n', qc_file);
if ~isempty(missing_subjects)
    fprintf('Missing/unavailable subjects: %s\n', strjoin(cellstr(missing_subjects), ', '));
end
end

function anova_tbl = compute_pilot_anova_phase2(results)
contrast = results.InteractionContrast;
n = numel(contrast);
df1 = 1;
df2 = n - 1;
if n < 2
    error('Need at least 2 subjects for a pilot interaction statistic.');
end
mu = mean(contrast);
sd = std(contrast, 0, 1);
se = sd / sqrt(n);
tval = mu / se;
Fval = tval ^ 2;
z = (df1 * Fval) / (df1 * Fval + df2);
cdf_val = betainc(z, df1 / 2, df2 / 2);
pval = 1 - cdf_val;
eta_p2 = (df1 * Fval) / (df1 * Fval + df2);
anova_tbl = table("ROI x Attention", n, df1, df2, mu, tval, Fval, pval, eta_p2, ...
    'VariableNames', {'Effect','SubjectsUsed','DF1','DF2','MeanInteractionContrast', ...
    'TValue','FValue','PValue','PartialEtaSquared'});
end

function make_subset_plot_phase2(results, out_file)
f = figure('Visible', 'off', 'Color', 'w', 'Position', [100 100 900 700]);
hold on
central_color = [0.76 0.31 0.74];
occipital_color = [0.39 0.79 0.77];
for i = 1:height(results)
    plot([1 2], [results.CentralAuditory(i), results.CentralVisual(i)], '-', 'Color', [central_color 0.45], 'LineWidth', 2);
    plot([1 2], [results.OccipitalAuditory(i), results.OccipitalVisual(i)], '-', 'Color', [occipital_color 0.45], 'LineWidth', 2);
    scatter([1 2], [results.CentralAuditory(i), results.CentralVisual(i)], 90, central_color, 'filled', 'MarkerFaceAlpha', 0.6);
    scatter([1 2], [results.OccipitalAuditory(i), results.OccipitalVisual(i)], 90, occipital_color, 'filled', 'MarkerFaceAlpha', 0.6);
end
plot([1 2], [mean(results.CentralAuditory), mean(results.CentralVisual)], 'k-', 'LineWidth', 4);
plot([1 2], [mean(results.OccipitalAuditory), mean(results.OccipitalVisual)], 'k-', 'LineWidth', 4);
xlim([0.8 2.2]);
xticks([1 2]);
xticklabels({'Auditory', 'Visual'});
ylabel('Residualized EEG spectral exponent (Phase 2)');
title(sprintf('Phase 2 Figure 3B reconstruction (n = %d)', height(results)));
set(gca, 'FontSize', 14, 'LineWidth', 1.2);
box off
exportgraphics(f, out_file, 'Resolution', 200);
close(f);
end
