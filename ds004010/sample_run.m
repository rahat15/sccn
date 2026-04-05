function sample_run(dataset_path, params)
% SAMPLE_RUN  Compute spectral exponent χ for each subject, with optional ASR
%
%   sample_run                         % cwd, default doASR = true
%   sample_run(root)                   % custom BIDS root, default doASR
%   sample_run(root, struct('doASR',0))% root + disable ASR

%% 0 · Inputs & defaults
if nargin<1 || isempty(dataset_path), dataset_path = pwd; end
if isstring(dataset_path), dataset_path = char(dataset_path); end

% default params
defs = struct('doASR', true);
if nargin<2 || isempty(params), params = defs; end
if ~isfield(params,'doASR'), params.doASR = defs.doASR; end

fprintf('ASR = %d\n', params.doASR);

%% 1 · EEGLAB bootstrap + BIDS plugin
assert(~isempty(which('eeglab.m')),'EEGLAB not on path');
clear global ALLEEG EEG CURRENTSET ALLCOM
eeglab nogui
eegDir = fileparts(which('eeglab.m'));
addpath(eegDir, fullfile(eegDir,'plugins','EEG-BIDS10.2'));

%% 2 · Discover subjects
D      = dir(fullfile(dataset_path,'sub-*'));
subIDs = {D([D.isdir]).name};
if isempty(subIDs), error('No sub-* folders in %s', dataset_path); end
fprintf('Found %d subjects in %s\n', numel(subIDs), dataset_path);

%% 3 · Prepare results
results = table('Size',[0 2], ...
    'VariableTypes',{'string','double'}, ...
    'VariableNames',{'Subject','Chi'});

%% 4 · Loop subjects
for i=1:numel(subIDs)
    sidFolder = subIDs{i};         % e.g. 'sub-01'
    sid       = sidFolder(5:end);  % -> '01'
    fprintf('\n--- %s ---\n', sidFolder);

    % 4a) Try lean BIDS import
    try
        [~,ALLEEG] = pop_importbids( ...
            'bidsroot', dataset_path, ...
            'subject',  sid);
        EEG = ALLEEG(1);
    catch ME
        warning('Could not import %s → %s\nFalling back to .set', sidFolder, ME.message);
        % fallback to first .set in sub-*/eeg/
        eegDir = fullfile(dataset_path,sidFolder,'eeg');
        S = dir(fullfile(eegDir,'*.set'));
        if isempty(S)
            warning('  No .set found for %s – skipping.', sidFolder);
            continue;
        end
        EEG = pop_loadset('filename',S(1).name,'filepath',eegDir);
    end

    % 4b) Resample + filter
    EEG = pop_resample(EEG,256);
    EEG = pop_eegfiltnew(EEG,0.5,[]);

    % 4c) ASR (if requested)
    if params.doASR
        EEG = clean_artifacts(EEG, ...
            'FlatlineCriterion',5, ...
            'ChannelCriterion',.8, ...
            'LineNoiseCriterion',4, ...
            'Highpass','off');
    end

    % 4d) Average reference
    EEG = pop_reref(EEG,[]);

    % 4e) Spectral exponent χ (3–55 Hz)
    data   = mean(EEG.data,1);
    [pxx,f] = pwelch(data, EEG.srate*2, [], 0:1:55, EEG.srate);
    idx    = f>=3 & f<=55;
    coef   = polyfit(log10(f(idx)), log10(pxx(idx)), 1);
    chi    = -coef(1);
    fprintf('%s → χ = %.3f\n', sidFolder, chi);

    % 4f) Record
    results = [results; {sidFolder, chi}]; %#ok<AGROW>
end

%% 5 · Write CSV
outCSV = fullfile(dataset_path,'multisubject_results.csv');
writetable(results, outCSV);
fprintf('\nSaved results to %s\n', outCSV);
disp(results);
end
