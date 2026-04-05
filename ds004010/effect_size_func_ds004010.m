

function out = effect_size_func_ds004010(EEG)
% Visual vs Auditory attention *blocks* (ds004010)
% Metric: spectral exponent (1/f slope) over PO/Occ ROI
% Window: 0.6–3.2 s after block onset (no ERP baseline)

assert(~isempty(EEG.trials), 'EEG must be epoched on block onsets.');

% ---- ROI (case-insensitive exact label matches) ----
roiLabels = {'PO7','PO3','POz','PO4','PO8','Pz','Oz','O1','O2'};
allLabs = lower(string({EEG.chanlocs.labels}));
roiIdx = [];
for i = 1:numel(roiLabels)
    roiIdx = [roiIdx; find(allLabs == lower(string(roiLabels{i})))]; %#ok<AGROW>
end
roiIdx = unique(roiIdx);
if isempty(roiIdx), warning('ROI labels not found.'); out = struct('effect_size', NaN, 'condA_mean', NaN, 'condB_mean', NaN); return; end

% ---- Time window (ms), clamp to what's available ----
t = EEG.times;                        % ms
wantStart = 600; wantEnd = 3200;      % 0.6–3.2 s
haveStart = min(t); haveEnd = max(t);
useStart  = max(wantStart, ceil(haveStart));   % clamp up to available
useEnd    = min(wantEnd,   floor(haveEnd));    % clamp down to available
if useEnd - useStart < 400               % too short to estimate slope
    warning('Usable window < 400 ms (%.0f–%.0f).', useStart, useEnd);
    out = struct('effect_size', NaN, 'condA_mean', NaN, 'condB_mean', NaN); return
end
mask = (t >= useStart & t <= useEnd);

% ---- Identify Visual vs Auditory *blocks* ----
visTags = lower(string({'Visual attention block','Viusal attention block'})); % include dataset typo
audTags = lower(string({'Auditory attention block'}));
nT = EEG.trials; isVis = false(nT,1); isAud = false(nT,1);
for k = 1:nT
    et = EEG.epoch(k).eventtype;
    if iscell(et), ets = lower(string(et)); else, ets = lower(string({et})); end
    isVis(k) = any(ismember(ets, visTags)) || any(contains(ets,"visual attention block")) || any(contains(ets,"viusal attention block"));
    isAud(k) = any(ismember(ets, audTags)) || any(contains(ets,"auditory attention block"));
end
nVis = sum(isVis); nAud = sum(isAud);
fprintf('Block-epoch counts: Visual=%d, Auditory=%d; ROI channels=%d; Window=%.0f–%.0f ms\n', nVis, nAud, numel(roiIdx), useStart, useEnd);
if nVis < 2 || nAud < 2, warning('Not enough block epochs.'); out = struct('effect_size', NaN, 'condA_mean', NaN, 'condB_mean', NaN); return; end

% ---- Per-epoch spectral exponent over ROI/window ----
fs = EEG.srate;
Xvis = nan(nVis,1); Xaud = nan(nAud,1);
segLenMax = 512;

v = 0; a = 0;
for k = 1:nT
    if ~(isVis(k) || isAud(k)), continue; end

    x = squeeze(mean(double(EEG.data(roiIdx, mask, k)), 1));  % [T x 1]
    if size(x,1) == 1, x = x.'; end
    x = detrend(x,'linear');

    L = numel(x);
    if L < 64, continue; end
    nperseg  = min(segLenMax, max(32, floor(L/2)));
    noverlap = floor(nperseg/2);

    [Pxx,F] = pwelch(x, nperseg, noverlap, [], fs);

    fMask = (F >= 2 & F <= 40) & ~(F >= 8 & F <= 13);  % skip alpha
    lf = log10(F(fMask));
    lp = log10(max(Pxx(fMask), realmin));
    if numel(lf) < 8, continue; end

    p = polyfit(lf, lp, 1);
    slope = p(1);

    if isVis(k), v = v+1; Xvis(v) = slope; end
    if isAud(k), a = a+1; Xaud(a) = slope; end
end
Xvis = Xvis(~isnan(Xvis)); Xaud = Xaud(~isnan(Xaud));
if numel(Xvis) < 2 || numel(Xaud) < 2, warning('Too few valid epochs after PSD.'); out = struct('effect_size', NaN, 'condA_mean', NaN, 'condB_mean', NaN); return; end

% ---- Hedges' g: Visual − Auditory ----
nv = numel(Xvis); na = numel(Xaud);
sv = std(Xvis,0,1); sa = std(Xaud,0,1);
sp = sqrt(((nv-1)*sv^2 + (na-1)*sa^2) / (nv+na-2));
if sp == 0, warning('Pooled SD = 0.'); out = struct('effect_size', NaN, 'condA_mean', NaN, 'condB_mean', NaN); return; end
d = (mean(Xvis) - mean(Xaud)) / sp;
J = 1 - 3/(4*(nv+na)-9);
g = J * d;
mA = mean(Xaud); mB = mean(Xvis);  % condA=Auditory, condB=Visual
out = struct('effect_size', g, 'condA_mean', mA, 'condB_mean', mB);
end


%----------------------------------------------------------------
% function g = effect_size_func_ds004010(EEG)
% % Returns a single numeric effect size (Hedges' g) for ds004010.
% % Effect = difference in baseline 1/f slope (spectral exponent)
% %          between Visual vs Auditory trials.
% %
% % g > 0  -> visual exponent > auditory (flatter spectrum)
% % g < 0  -> visual exponent < auditory (steeper spectrum)
% 
% assert(~isempty(EEG.trials), 'EEG must be epoched first.');
% 
% fs = EEG.srate;
% t  = EEG.times;                 % ms
% bMask = t >= -500 & t < 0;      % baseline window
% 
% % Event tags present in ds004010 after your import
% audTags = {'Auditory target onset','Auditory noise onset'};
% visTags = {'Visual target onset','Visual noise onset'};
% 
% % Identify which epochs are Auditory vs Visual
% nT = EEG.trials;
% isAud = false(nT,1); isVis = false(nT,1);
% for k = 1:nT
%     et = EEG.epoch(k).eventtype;
%     if iscell(et), et = string(et); else, et = string({et}); end
%     isAud(k) = any(ismember(et, audTags));
%     isVis(k) = any(ismember(et, visTags));
% end
% % Fallback: case-insensitive contains, if needed
% if ~any(isAud) && ~any(isVis)
%     for k = 1:nT
%         et = lower(string(EEG.epoch(k).eventtype));
%         isAud(k) = any(contains(et,"auditory target onset") | contains(et,"auditory noise onset"));
%         isVis(k) = any(contains(et,"visual target onset")   | contains(et,"visual noise onset"));
%     end
% end
% 
% % Per-epoch spectral exponent from baseline (mean across channels)
% Xaud = []; Xvis = [];
% nperseg_max = 256;
% 
% for k = 1:nT
%     x = double(mean(EEG.data(:, bMask, k), 1));   % 1 x timepoints
%     L = numel(x);
%     if L < 64, continue; end                      % too short to trust
%     nperseg  = min(nperseg_max, max(32, floor(L/2)));
%     noverlap = floor(nperseg/2);
% 
%     [Pxx, F] = pwelch(x, nperseg, noverlap, [], fs);
%     % Use 2–40 Hz and skip 8–13 Hz (reduce alpha peak bias)
%     fMask = F >= 2 & F <= 40 & ~(F >= 8 & F <= 13);
%     lf = log10(F(fMask));
%     lp = log10(max(Pxx(fMask), realmin));         % avoid -Inf
% 
%     p = polyfit(lf, lp, 1);
%     slope = p(1);                                 % spectral exponent
% 
%     if isAud(k), Xaud(end+1,1) = slope; end %#ok<AGROW>
%     if isVis(k), Xvis(end+1,1) = slope; end %#ok<AGROW>
% end
% 
% % Compute Hedges' g (visual − auditory). Return NaN if not enough data.
% if numel(Xaud) < 2 || numel(Xvis) < 2
%     g = NaN;
%     return
% end
% na = numel(Xaud); nv = numel(Xvis);
% sa = std(Xaud);   sv = std(Xvis);
% sp = sqrt(((na-1)*sa^2 + (nv-1)*sv^2) / (na+nv-2));
% d  = (mean(Xvis) - mean(Xaud)) / sp;
% J  = 1 - (3/(4*(na+nv)-9));       % small-sample correction
% g  = J * d;
% end
% 



