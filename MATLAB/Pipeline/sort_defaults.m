function P = sort_defaults()
% SORT_DEFAULTS  Default settings for spike sorting (steps 1-3). These are the
% same settings as in spike_sort_steps123.m. Override them in
% run_full_pipeline.m (P.name = value) with the values you chose and justified.

% ---- Step 1: filtering + detection ----
P.band       = [300 6000];   % band-pass (Hz); justify from the spectrum figure
P.filtOrder  = 3;            % Butterworth order (filtfilt doubles it, zero phase)
P.useCMR     = true;         % subtract the median across sites at each sample
P.detector   = 'amplitude';  % 'amplitude' (threshold on -x) or 'neo'
P.kThr       = 4.5;          % amplitude threshold in units of noise sigma
P.neoC       = 8;            % NEO threshold = neoC * mean(NEO)
P.deadMs     = 0.5;          % minimum gap between detections on one site (ms)
P.exampleChannel = [];       % CH number shown in the step 1 figures ([] = middle site)
% ---- Step 2: multichannel event merging ----
P.mergeMs    = 0.5;          % detections closer than this in time (ms) ...
P.mergeUm    = 50;           % ... and closer than this in space (um) are one spike
P.preMs      = 0.67;         % waveform before the trough (ms)
P.postMs     = 1.33;         % waveform after the trough (ms)
P.nNeigh     = 10;           % sites per event neighbourhood (home + 9 nearest)
% ---- Step 3: clustering ----
P.nPC        = 6;            % principal components per home site
P.maxK       = 5;            % max clusters tried per home site (best by BIC)
P.maxFit     = 5000;         % spikes used to fit each mixture model
P.minSpikes  = 50;           % ignore sites/clusters with fewer spikes
P.usePosition = true;        % add each spike's estimated position to the features
P.posWeight  = 1;            % weight of position relative to waveform shape
P.noiseSpreadRatio = 2.5;    % much broader cluster than the site's main one -> unsorted
P.mergeUnimodal = true;      % merge clusters that form one population (no dip)
P.unimodalRatio = 0.75;      % valley/peak above this -> merge
P.unitMergeCorr = 0.92;      % merge clusters whose full-probe templates correlate above this
P.unitMergeUm   = 40;        % ... and whose peak sites are within this distance (um)
P.refrMs     = 1.5;          % refractory period (ms)
P.mergeViolTol = 0.005;      % merging may not raise the ISI violation fraction more than this
P.seed       = 0;            % random seed (reproducible clustering)
end
