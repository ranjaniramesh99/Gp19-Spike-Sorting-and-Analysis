function D = load_and_filter(dataDir, chanMapFile, P)
% LOAD_AND_FILTER  Step 1 (first half): load every connected channel in
% channel-map order, band-pass filter it (zero phase), subtract the median
% across sites (common median reference) and estimate each site's noise.
%   P : sorting settings (P.band, P.filtOrder, P.useCMR, P.exampleChannel);
%       missing fields fall back to 300-6000 Hz, order 3, CMR on.
% Returns D with X (sites x samples, single), sig (noise sigma, uV), xs, ys
% (site positions, um), chans (CH file number of each site), sites (index
% into the channel map), FS, t0 (Open Ephys time of sample 1, s), nS, and
% 30 s of the example site's raw signal (exRaw) for the figures.
% Needs load_open_ephys_data.m on the path.
if ~isfield(P, 'band'), P.band = [300 6000]; end
if ~isfield(P, 'filtOrder'), P.filtOrder = 3; end
if ~isfield(P, 'useCMR'), P.useCMR = true; end
if ~isfield(P, 'exampleChannel'), P.exampleChannel = []; end

[~, ~, ext] = fileparts(chanMapFile);
if strcmpi(ext, '.mat')
    CM = load(chanMapFile);
else
    CM = run_chanmap(chanMapFile);
end
connected = logical(CM.connected(:));
sites = find(connected);
chans = CM.chanMap(sites); chans = chans(:);
xs = CM.xcoords(sites); xs = xs(:);
ys = CM.ycoords(sites); ys = ys(:);
nSites = numel(sites);
fprintf('%d of %d sites connected.\n', nSites, numel(connected));

if isempty(P.exampleChannel)
    exSite = round(nSites / 2);
else
    exSite = find(chans == P.exampleChannel, 1);
    if isempty(exSite)
        warning('CH%d is not a connected site; using the middle site for the figures.', P.exampleChannel);
        exSite = round(nSites / 2);
    end
end

f = dir(fullfile(dataDir, '*_CH*.continuous'));
if isempty(f), error('No *_CH*.continuous files in %s', dataDir); end
tok = regexp(f(1).name, '^(.*)_CH\d+\.continuous$', 'tokens', 'once');
prefix = tok{1};

fprintf('Loading and filtering %d channels from %s\n', nSites, dataDir);
for k = 1:nSites
    [x, ts, info] = load_open_ephys_data(fullfile(dataDir, sprintf('%s_CH%d.continuous', prefix, chans(k))));
    x = x(:)'; ts = double(ts(:));
    if numel(ts) ~= numel(x) || isempty(ts) || any(~isfinite(ts))
        error('CH%d: expected one finite timestamp (seconds) per sample.', chans(k));
    end
    fs = info.header.sampleRate; if ischar(fs), fs = str2double(fs); end
    if k == 1
        FS = fs; t0 = ts(1); nS = numel(x);
        assert(isfinite(FS) && FS > 0 && P.band(1)>0 && P.band(2)>P.band(1) && P.band(2)<FS/2, 'Invalid sampling rate or filter band');
        [z, poles, gain] = butter(P.filtOrder, P.band / (FS / 2), 'bandpass');
        [sos, g] = zp2sos(z, poles, gain);
        X = zeros(nSites, nS, 'single');
        if isfield(CM, 'fs') && ~isempty(CM.fs) && CM.fs ~= FS
            warning('Channel map fs (%g) differs from the file header (%g).', CM.fs, FS);
        end
    end
    if fs ~= FS, error('Sampling rate differs on CH%d.', chans(k)); end
    if numel(x) ~= nS || abs(ts(1)-t0) > 0.1/FS
        error('CH%d: channel length/start time differs; align recordings before sorting.', chans(k));
    end
    if any(abs(diff(ts)-1/FS) > 0.1/FS)
        error('CH%d: timestamp gap or reset; segment the recording before sorting.', chans(k));
    end
    if any(~isfinite(x)), error('CH%d contains nonfinite voltage.', chans(k)); end
    if k == exSite, exRaw = x(1:min(nS, round(30 * FS))); end
    X(k, :) = single(filtfilt(sos, g, x(1:nS)));
    fprintf('  %d/%d (CH%d)\n', k, nSites, chans(k));
end
clear x
fprintf('Recording: %.1f s at %g Hz\n', nS / FS, FS);
if P.useCMR
    for s = 1:1e6:nS
        idx = s:min(nS, s + 1e6 - 1);
        X(:, idx) = X(:, idx) - median(X(:, idx), 1);
    end
end
sig = zeros(nSites, 1);
for k = 1:nSites
    v = double(X(k,:)); sig(k) = median(abs(v-median(v))) / 0.67448975;
end
if any(~isfinite(sig) | sig <= 0), error('Flat or invalid referenced channel; review channel map.'); end
exRaw = exRaw(1:min(numel(exRaw), nS));
D = struct('X', X, 'sig', sig, 'xs', xs, 'ys', ys, 'chans', chans, 'sites', sites, ...
           'FS', FS, 't0', t0, 'nS', nS, 'exSite', exSite, 'exRaw', exRaw, ...
           'nChannelsTotal', numel(connected));
end

function CM = run_chanmap(file)
% A channel map saved as a .m script that defines chanMap, xcoords, ycoords,
% connected (and fs). Its text is evaluated rather than run as a script,
% because MATLAB refuses a script that defines a variable with its own name.
V = eval_script_file(file);
need = {'chanMap', 'xcoords', 'ycoords'};
for k = 1:numel(need)
    if ~isfield(V, need{k}), error('%s does not define %s.', file, need{k}); end
end
CM = struct('chanMap', V.chanMap, 'xcoords', V.xcoords, 'ycoords', V.ycoords);
if isfield(V, 'connected'), CM.connected = V.connected; else, CM.connected = true(size(V.chanMap)); end
if isfield(V, 'fs'), CM.fs = V.fs; end
end
