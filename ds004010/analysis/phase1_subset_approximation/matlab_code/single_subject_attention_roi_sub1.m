function out = single_subject_attention_roi_sub1(dataset_dir)
% SINGLE_SUBJECT_ATTENTION_ROI_SUB1
% Convenience wrapper around ATTENTION_ROI_SUBJECT_SUMMARY for sub-1.

if nargin < 1 || isempty(dataset_dir)
    dataset_dir = fullfile(pwd, 'data');
end
if isstring(dataset_dir)
    dataset_dir = char(dataset_dir);
end

subject_dir = fullfile(dataset_dir, 'sub-1');
results_dir = fullfile(dataset_dir, 'results');
out = attention_roi_subject_summary(subject_dir, results_dir);

fprintf('\nSingle-subject attention-ROI spectral exponent summary for sub-1\n');
fprintf('Window: 600-3200 ms after block onset\n');
fprintf('Retained block epochs: %d\n', height(out.epoch_table));
disp(out.summary);
fprintf('Visual-Auditory change (Central):   %.6f\n', out.central_delta);
fprintf('Visual-Auditory change (Occipital): %.6f\n', out.occipital_delta);
fprintf('Difference-of-differences:          %.6f\n', out.interaction_contrast);
fprintf('Saved summary CSV: %s\n', out.summary_file);
fprintf('Saved epoch CSV:   %s\n', out.detail_file);
fprintf('Saved figure:      %s\n', out.fig_file);

end
