function S = sort_spikes(D, P)
% SORT_SPIKES  Steps 1 (detection), 2 (merging across sites) and 3
% (clustering) on the filtered data D from load_and_filter.
% Returns S with:
%   units   sorted units (spikes = sample numbers, spikeTimesSec on the
%           Open Ephys clock, tmpl, home site, x, y, SNR, ...), ordered by depth
%   t, c    every spike event after step 2 (sample, home site); used later
%           as "other spikes" for isolation metrics
%   tRaw, cRaw, aRaw, keep   all detections before merging, and which survived
%   siteInfo                 per-site PCA and clustering results (figures)
rng(P.seed);
FS = D.FS; xs = D.xs(:); ys = D.ys(:); sig = D.sig(:);
P.pre  = round(P.preMs  * FS / 1000);
P.post = round(P.postMs * FS / 1000);

fprintf('\n--- Step 1: detection (%s, threshold %s) ---\n', P.detector, ...
        ternary(strcmpi(P.detector, 'amplitude'), sprintf('-%.1f sigma', P.kThr), sprintf('%g x mean NEO', P.neoC)));
[tRaw, cRaw, aRaw] = sort_detect(D.X, sig, P, FS);
fprintf('%d detections across %d sites (%.1f per second per site)\n', numel(tRaw), numel(sig), ...
        numel(tRaw) / numel(sig) / (D.nS / FS));

fprintf('\n--- Step 2: merging coincident detections (%.1f ms, %g um) ---\n', P.mergeMs, P.mergeUm);
[tRaw, o] = sort(tRaw); cRaw = cRaw(o); aRaw = aRaw(o);
keep = sort_merge_events(tRaw, cRaw, aRaw, xs, ys, P, FS);
t = tRaw(keep); c = cRaw(keep); amp = aRaw(keep);
fprintf('%d detections -> %d spike events (%.2f detections per event)\n', numel(tRaw), numel(t), numel(tRaw) / max(1, numel(t)));

fprintf('\n--- Step 3: clustering each home site (PCA%s + Gaussian mixture, BIC) ---\n', ...
        ternary(P.usePosition, ' + position', ''));
[clusters, siteInfo] = sort_cluster_sites(D.X, t, c, xs, ys, sig, P);
fprintf('%d clusters on all sites\n', numel(clusters));
units = sort_merge_units(D.X, clusters, xs, ys, P, FS);
fprintf('%d units after merging clusters with matching footprints\n', numel(units));
if isempty(units), error('No units found: check the detection threshold and the step 1 figures.'); end

nR = size(D.X, 1);
for u = 1:numel(units)
    T = units(u).tmpl; spk = units(u).spikes;
    [trough, home] = min(min(T, [], 2));
    units(u).home = home; units(u).x = xs(home); units(u).y = ys(home);
    units(u).nSpikes = numel(spk);
    units(u).rateHz = numel(spk) / (D.nS / FS);
    units(u).ampUv = -trough;
    units(u).snr = -trough / sig(home);
    isi = diff(spk) / FS * 1000;
    units(u).isiViolPct = 100 * mean(isi < P.refrMs);
    units(u).spikeTimesSec = D.t0 + (spk - 1) / FS;      % same clock as the TTL events
end
[~, o] = sort([units.y]); units = units(o);
fprintf('\n%4s %7s %8s %8s %6s %7s %7s %7s\n', 'unit', 'nSpk', 'rate', 'amp', 'SNR', 'ISI%', 'x', 'y');
for u = 1:numel(units)
    U = units(u);
    fprintf('%4d %7d %6.1fHz %6.0fuV %6.1f %6.2f%% %5.0fum %5.0fum\n', u, U.nSpikes, U.rateHz, ...
            U.ampUv, U.snr, U.isiViolPct, U.x, U.y);
end

S.units = units; S.t = t; S.c = c; S.amp = amp;
S.tRaw = tRaw; S.cRaw = cRaw; S.aRaw = aRaw; S.keep = keep;
S.siteInfo = siteInfo; S.P = P; S.nClusters = numel(clusters);
end

function s = ternary(c, a, b)
if c, s = a; else, s = b; end
end
