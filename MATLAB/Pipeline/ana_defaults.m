function O = ana_defaults()
% ANA_DEFAULTS  Default settings for the analysis steps 4, 6-7 and 8.
% Change any of these in run_analysis.m (O.name = value) rather than here,
% so the defaults stay documented in one place.

% ---------- Output ----------
O.outDir      = 'analysis_output';  % figures and tables are written here
O.saveFigs    = true;
O.figRes      = 150;                % dpi of saved PNGs
O.closeFigs   = true;               % close each figure after saving it
O.maxCards    = 60;                 % max number of per-unit figures per dataset

% ---------- Waveforms ----------
O.waveMs      = [-0.67 1.33];       % window around each spike for templates (ms)
O.featMs      = [-0.5 1.0];         % window used for isolation features (ms)

% ---------- Step 4: quality metrics ----------
O.refrMs      = 1.5;    % refractory period for ISI violations (ms)
O.censorMs    = 0.5;    % shortest possible ISI in a unit (merge window / dead time, ms)
O.nNeighQ     = 6;      % sites (peak + nearest) used for isolation features
O.nFeat       = 8;      % principal components used for isolation distance / L-ratio
O.isoRadiusUm = 50;     % events/units whose peak is this close count as neighbours
O.maxUnitSpikes  = 3000;   % subsample big units for speed
O.maxOtherSpikes = 30000;
O.presenceBinS   = 30;     % presence ratio: fraction of 30 s bins with spikes
% Criteria for calling a cluster a single unit (all must pass):
O.minSNR       = 4;     % template trough / noise sigma on the peak site
O.maxFp        = 0.10;  % estimated contamination from ISI violations (Hill et al. 2011)
O.minIsoDist   = 20;    % isolation distance (Schmitzer-Torbert et al. 2005)
O.maxAmpCutoff = 0.10;  % estimated fraction of spikes lost below threshold
O.minPresence  = 0.90;  % fraction of the recording in which the unit fires
O.maxDecayRho  = -0.5;  % footprint must fall off with distance (Spearman rho)
O.decayRadiusUm = 60;   % ... measured on sites within 60 um of the peak (beyond that,
                        %     sites are at noise level and only scramble the ranking)
% A cluster is called noise if:
O.noiseSNR     = 2.5;   % template barely above noise, or
O.noiseRho     = 0;     % amplitude does not decrease with distance from the peak

% ---------- Second sorter (per-channel NEO + k-means) ----------
O.neoC        = 8;      % NEO threshold = neoC * mean(NEO)
O.deadMs      = 0.5;
O.kmMaxK      = 4;      % clusters tried per channel
O.kmSilMin    = 0.5;    % below this silhouette, keep the channel as one cluster
O.kmNPC       = 3;
O.minSpikes   = 50;
O.dupFrac     = 0.5;    % clusters sharing >50% of spikes on nearby channels = same neuron
O.mergeUm     = 50;     % merge radius used in step 2 of the sorter
O.mergeMs     = 0.5;    % merge window used in step 2 of the sorter
O.matchTolMs  = 0.5;    % spike-time tolerance when comparing two sortings

% ---------- Steps 6-7: stimulus responses ----------
O.ttlOffset = [];       % explicit reviewed offset if counts differ; [] auto only if unambiguous
O.maxTTLErrorMs = 5;
O.addStimDelay  = false;      % true if the TTL marks trial start and tone starts delay(ms) later
O.spontMs       = [-100 0];   % spontaneous window relative to tone onset (ms)
O.windowMode    = 'fixed';     % 'auto' = [latency, latency + tone duration]; 'fixed' = below
O.respStartMs   = 10;         % fixed / fallback response window starts here (ms)
O.respExtraMs   = 50;         % ... and ends at tone duration + this (ms)
O.rasterPreMs   = 100;        % raster/PSTH: time before onset (ms)
O.rasterPostMs  = 200;        % raster/PSTH: time after tone offset (ms)
O.psthBinMs     = 5;
O.latSdThr      = 3;          % latency: PSTH exceeds spont mean + 3 SD ...
O.latConsecMs   = 3;          % ... for 3 consecutive 1-ms bins
O.minLatencyMs  = 5;
O.maxLatencyMs  = 100;
O.alphaResp     = 0.05;       % significance level (Bonferroni over frequencies at BF)
O.vsSkipMs      = 10;         % phase locking: skip the first 10 ms of the tone
O.vsRayleighThr = 13.8;       % Rayleigh 2*n*VS^2 > 13.8  <=>  p < 0.001
O.vsMaxHz       = 5000;       % above this, spike timing is too coarse to measure phase
O.vsMinSpikes   = 10;         % VS is not computed from fewer spikes than this

% ---------- Step 8: cross-correlograms ----------
O.includeLabels = {'single'}; % which units enter the pairwise analysis
O.ccgBinMs    = 0.5;
O.ccgMaxLagMs = 50;
O.sabSigmaMs  = 10;     % Stark & Abeles (2009) partially hollow Gaussian baseline
O.sabHollow   = 0.6;
O.fastWinMs   = 5;      % test for fast correlations within +/- 5 ms
O.monoLagMs   = [1 4];  % peak at 1-4 ms on one side: putative monosynaptic
O.syncLagMs   = 1;      % peak within +/- 1 ms: synchrony / common input
O.ccgAlpha    = 0.01;   % family-wise, Bonferroni over tested bins
O.dupRatio    = 5;      % zero-lag peak > 5x baseline: possibly the same neuron twice
O.shiftBinMs  = 1;      % shift-predictor CCG resolution
O.broadWinMs  = 10;     % excess correlation summed within +/- 10 ms
O.broadZ      = 3;
end
