bids_parameters = {'bidstask','MAVIS','bidsevent','on','bidschanloc','on', ...
                   'eventtype','value'};

preproc.highpass = 1.0;
preproc.lowpass  = 45.0;
preproc.reref    = 'average';
% 
% preproc.epoch_triggers = {'Auditory noise onset','Visual noise onset', ...
%                           'Auditory target onset','Visual target onset'};
preproc.epoch_triggers = { ...
    'Viusal attention block', ...  % dataset has this typo
    'Visual attention block', ...  % include correct spelling just in case
    'Auditory attention block'};
preproc.epoch_window   = [-0.2 3.2];   % seconds
preproc.baseline       = [];     % ms
effect_size_function = @effect_size_func_ds004010;
