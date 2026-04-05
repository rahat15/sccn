function run_multiverse(bidsroot)
% RUN_MULTIVERSE  Compare preprocessing pipelines on spectral exponent χ
%
%   run_multiverse                       % run in current folder
%   run_multiverse('/path/to/BIDSroot')  % specify BIDS dataset
%
% For each subject this script loads data via **pop_importbids** (lean
% argument set), applies two pipelines (Full = with ASR; Minimal = no ASR),
% computes a whole‑session spectral exponent χ (3–55 Hz), and writes a CSV
% summarising χ per subject × pipeline.

%% 0) EEGLAB bootstrap
if nargin<1 || isempty(bidsroot), bidsroot = pwd; end
assert(~isempty(which('eeglab.m')),'EEGLAB not on path');
clear global ALLEEG EEG CURRENTSET ALLCOM;
addpath(fileparts(which('eeglab.m')));
eeglab nogui;

%% 1) Discover subjects
subs   = dir(fullfile(bidsroot,'sub-*'));
subIDs = {subs.name};

%% 2) Define preprocessing pipelines
pipelines = struct( ...
    'name',  {'Full','Minimal'}, ...
    'doASR', {true,   false}   ...
);

%% 3) Results table
results = table('Size',[0 3], ...
    'VariableTypes',{'string','string','double'}, ...
    'VariableNames',{'Subject','Pipeline','Chi'});

%% 4) Loop pipelines × subjects
for p = 1:numel(pipelines)
    opt = pipelines(p);
    fprintf('\n=== Pipeline: %s (ASR=%d) ===\n', opt.name, opt.doASR);

    for s = 1:numel(subIDs)
        sidFolder = subIDs{s};          % e.g. 'sub-1'
        sid       = sidFolder(5:end);   % -> '1'

        %% 4a) Import via BIDS plugin (lean call)
        try
            [~, ALLEEG] = pop_importbids( ...
                'bidsroot', bidsroot, ...
                'subject',  sid      ...
            );
            EEG = ALLEEG(1);
        catch ME
            warning('pop_importbids failed for %s (\n%s). Falling back to pop_loadset.', sid, ME.message);
            eegDir = fullfile(bidsroot, sidFolder, 'eeg');
            S = dir(fullfile(eegDir,'*.set'));
            if isempty(S), warning('No .set for %s, skipping.', sid); continue; end
            EEG = pop_loadset('filename',S(1).name,'filepath',eegDir);
        end

        %% 4b) Preprocessing
        EEG = pop_resample(EEG,256);
        EEG = pop_eegfiltnew(EEG,0.5,[]);
        if opt.doASR
            EEG = clean_artifacts(EEG, ...
                'FlatlineCriterion',  5, ...
                'ChannelCriterion',   0.8, ...
                'LineNoiseCriterion', 4, ...
                'Highpass',          'off' ...
            );
        end
        EEG = pop_reref(EEG,[]);

        %% 4c) Spectral exponent χ (3–55 Hz)
        data     = mean(EEG.data,1);
        [pxx,f]  = pwelch(data, EEG.srate*2, [], 0:1:55, EEG.srate);
        idx      = f>=3 & f<=55;
        coef     = polyfit(log10(f(idx)), log10(pxx(idx)), 1);
        chi      = -coef(1);
        fprintf('%s | %s → χ = %.3f\n', sidFolder, opt.name, chi);

        %% 4d) Append result
        results = [results; {sidFolder, opt.name, chi}];
    end
end

%% 5) Save CSV
outCSV = fullfile(bidsroot,'multiverse_results.csv');
writetable(results, outCSV);
fprintf('\nSaved multiverse results to %s\n', outCSV);
disp(results);
end
