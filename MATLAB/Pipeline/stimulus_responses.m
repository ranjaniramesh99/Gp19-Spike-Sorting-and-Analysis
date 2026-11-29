function [R, F] = stimulus_responses(units, TR, O)
% STIMULUS_RESPONSES  Steps 6-7: stimulus-aligned spike trains and response
% properties for every unit.
%   units : struct array with .spikeTimesSec (s, same clock as TR.onsetSec)
%   TR    : trial table from make_trial_table (struct or MATLAB table)
%   O     : options from ana_defaults
% For each unit (R(u)):
%   spontRate     mean rate in O.spontMs before tone onset (spikes/s)
%   latencyMs     first time the PSTH (trials near BF, loudest level) exceeds
%                 spont mean + O.latSdThr SD for O.latConsecMs ms
%   fslMs         median first-spike latency on those trials
%   win           response window used (ms after onset)
%   tune          driven rate per level x frequency (row 1 = loudest)
%   tuneP         paired t-test, driven vs spontaneous, per level x frequency
%   bfHz          best frequency: peak of the (3-point smoothed) tuning curve
%                 at the loudest level
%   magnitude     driven - spontaneous rate at BF (spikes/s)
%   responsive    driven > spontaneous on trials at BF and its two neighbouring
%                 frequencies (paired t-test), p < O.alphaResp / nFreq (Bonferroni)
%   tuned         one-way ANOVA across frequencies, p < 0.05
%   bw50Oct       bandwidth where the response is >= 50% of its peak (octaves)
%   thresholdDb, cfHz   lowest level with a significant response, and the
%                 frequency of the largest response at that level
%                 (only if more than one level was presented)
%   vs, vsR, vsSig  vector strength (synchronisation index) to the tone
%                 frequency per frequency, Rayleigh statistic 2nVS^2,
%                 significant if > O.vsRayleighThr and f <= O.vsMaxHz
if nargin < 3, O = ana_defaults(); end
if ~isstruct(TR), TR = table2struct(TR, 'ToScalar', true); end

freqs = unique(TR.freqHz(:));
nF = numel(freqs);
attn = TR.attnDb(:);
attn(isnan(attn)) = 0;
levKeys = unique(attn);                       % ascending attenuation: row 1 = loudest
nL = numel(levKeys);
levDb = nan(nL, 1);
for l = 1:nL
    v = TR.levelDb(attn == levKeys(l));
    v = v(~isnan(v));
    if ~isempty(v), levDb(l) = median(v); end
end
[~, fi] = ismember(TR.freqHz(:), freqs);
[~, li] = ismember(attn, levKeys);
onset = TR.onsetSec(:);
dur = TR.durMs(:);
nTr = numel(onset);
step = median(diff(log2(freqs)));
if isempty(step) || isnan(step), step = 1; end

F.freqs = freqs; F.levKeys = levKeys; F.levDb = levDb; F.nL = nL; F.nF = nF;
F.fi = fi; F.li = li; F.durMed = median(dur); F.nTr = nTr; F.step = step;
F.stimNum = TR.stimNum(:);

spWin = O.spontMs;
preMs = max(O.rasterPreMs, -spWin(1));
postMs = max([O.rasterPostMs,O.respExtraMs,O.maxLatencyMs]);
top = 1;                                      % loudest level
topTr = li == top;
nU = numel(units);
R = struct([]);

for u = 1:nU
    st = sort(units(u).spikeTimesSec(:));
    % ---------- spikes relative to each tone onset (ms) ----------
    lo = count_le(st, onset - preMs / 1000 - 1e-9) + 1;
    hi = count_le(st, onset + (dur + postMs) / 1000);
    rel = cell(nTr, 1);
    for t = 1:nTr
        rel{t} = (st(lo(t):hi(t)) - onset(t)) * 1000;
    end
    cntIn = @(t, a, b) sum(rel{t} >= a & rel{t} < b);

    spont = zeros(nTr, 1);
    for t = 1:nTr, spont(t) = cntIn(t, spWin(1), spWin(2)) / (diff(spWin) / 1000); end
    spontMean = mean(spont); spontSd = std(spont);

    % ---------- first pass: fixed window, to find the frequencies that drive the unit ----------
    d0 = zeros(nTr, 1);
    for t = 1:nTr
        w = [O.respStartMs, dur(t) + O.respExtraMs];
        d0(t) = cntIn(t, w(1), w(2)) / (diff(w) / 1000);
    end
    tune0 = accumarray(fi(topTr), d0(topTr)-spont(topTr), [nF 1], @mean, NaN)';
    [~, bf0] = max(smooth3(tune0), [], 'omitnan');

    % ---------- latency from the PSTH of trials near BF ----------
    selT = find(topTr & abs(fi - bf0) <= 2);
    [latency, fsl] = estimate_latency(rel(selT), O, spWin);

    % ---------- final response window ----------
    if strcmp(O.windowMode, 'auto') && ~isnan(latency)
        winStart = latency; winEndExtra = latency;      % [lat, lat + duration]
    else
        winStart = O.respStartMs; winEndExtra = O.respExtraMs;
    end
    drv = zeros(nTr, 1); drvCnt = zeros(nTr, 1); wl = zeros(nTr, 1);
    for t = 1:nTr
        w = [winStart, dur(t) + winEndExtra];
        wl(t) = diff(w) / 1000;
        drvCnt(t) = cntIn(t, w(1), w(2));
        drv(t) = drvCnt(t) / wl(t);
    end

    % ---------- tuning per level x frequency ----------
    net = nan(nL,nF); tune = nan(nL, nF); tsem = nan(nL, nF); tp = nan(nL, nF); tn = zeros(nL, nF);
    for l = 1:nL
        for f = 1:nF
            s = li == l & fi == f;
            if ~any(s), continue; end
            dd = drv(s) - spont(s);
            tune(l, f) = mean(drv(s)); net(l,f)=mean(dd);
            tn(l, f) = sum(s);
            tsem(l, f) = std(drv(s)) / sqrt(sum(s));
            tp(l, f) = paired_t_p(dd);
        end
    end
    resp = net(top,:);
    sm = smooth3(resp);
    [~, bfIdx] = max(sm, [], 'omitnan');
    magnitude = resp(bfIdx);
    sBF = topTr & abs(fi - bfIdx) <= 1;          % BF and its two neighbours, pooled
    pBF = tp(top,bfIdx); % test the selected frequency; correct over all tested frequencies
    responsive = magnitude > 0 && pBF < O.alphaResp / nF;
    pTuned = anova_p(drv(topTr), fi(topTr));
    bsel=topTr & fi==bfIdx; spikesPerTone=mean(drvCnt(bsel)-spont(bsel).*wl(bsel));

    % ---------- bandwidth ----------
    bw50 = NaN; bwSig = NaN;
    if max(sm,[],'omitnan') > 0
        above = sm >= 0.5 * max(sm);
        [a1, a2] = contiguous(above, bfIdx);
        bw50 = log2(freqs(a2) / freqs(a1)) + step;
    end
    sigF = tp(top, :) < O.alphaResp/nF & resp > 0;
    if sigF(bfIdx)
        [a1, a2] = contiguous(sigF, bfIdx);
        bwSig = log2(freqs(a2) / freqs(a1)) + step;
    end

    % ---------- threshold and CF (only with several levels) ----------
    thresholdDb = NaN; cfHz = NaN; thrKey = NaN;
    if nL > 1
        for l = nL:-1:1                         % quietest to loudest
            r = net(l,:);
            sg = tp(l, :) < O.alphaResp & r > 0;
            if any(tp(l,:) < O.alphaResp/(nF*nL) & r>0)
                thrKey = levKeys(l);
                if ~isnan(levDb(l)), thresholdDb = levDb(l); end
                r(~(tp(l,:) < O.alphaResp/(nF*nL) & r>0))=-Inf; [~,ci]=max(r);
                cfHz = freqs(ci);
                break;
            end
        end
    end

    % ---------- phase locking (vector strength) ----------
    vs = nan(1, nF); vsN = zeros(1, nF); vsR = nan(1, nF);
    for f = 1:nF
        s = find(topTr & fi == f);
        ph = [];
        for t = s'
            x = rel{t}; x = x(x >= O.vsSkipMs & x < dur(t));
            ph = [ph; 2 * pi * freqs(f) * x(:) / 1000]; %#ok<AGROW>
        end
        vsN(f) = numel(ph);
        if vsN(f) >= O.vsMinSpikes          % too few spikes give meaningless VS
            vs(f) = abs(mean(exp(1i * ph)));
            vsR(f) = 2 * vsN(f) * vs(f)^2;
        end
    end
    vsSig = vsR > O.vsRayleighThr & freqs(:)' <= O.vsMaxHz;
    vsBest = NaN; fMaxLock = NaN;
    if any(vsSig), vsBest = max(vs(vsSig)); fMaxLock = max(freqs(vsSig)); end

    % ---------- PSTHs ----------
    edges = -preMs:O.psthBinMs:(min(dur) + postMs);
    tc = edges(1:end-1) + O.psthBinMs / 2;
    psthAll = psth_rate(rel(topTr), edges);
    psthBF = psth_rate(rel(topTr & abs(fi - bfIdx) <= 1), edges);

    r = struct();
    r.unit = u;
    if isfield(units, 'label'), r.label = units(u).label; else, r.label = ''; end
    if isfield(units, 'x'), r.x = units(u).x; r.y = units(u).y; else, r.x = NaN; r.y = NaN; end
    r.nSpikes = numel(st);
    r.spontRate = spontMean; r.spontSd = spontSd;
    r.latencyMs = latency; r.fslMs = fsl;
    r.win = [winStart, F.durMed + winEndExtra];
    r.tuneNet=net; r.thresholdAttnDb=thrKey; r.tune = tune; r.tuneSem = tsem; r.tuneP = tp; r.tuneN = tn;
    r.bfIdx = bfIdx; r.bfHz = freqs(bfIdx);
    r.magnitude = magnitude; r.spikesPerTone = spikesPerTone;
    r.pBF = pBF; r.responsive = responsive;
    r.pTuned = pTuned; r.tuned = pTuned < 0.05;
    r.bw50Oct = bw50; r.bwSigOct = bwSig;
    r.thresholdDb = thresholdDb; r.cfHz = cfHz;
    r.vs = vs; r.vsN = vsN; r.vsR = vsR; r.vsSig = vsSig;
    r.vsAtBF = vs(bfIdx); r.vsBest = vsBest; r.fMaxLockHz = fMaxLock;
    r.psthT = tc; r.psthAll = psthAll; r.psthBF = psthBF;
    r.rel = rel;
    if isempty(R), R = r; else, R(end+1) = r; end %#ok<AGROW>

    fprintf('  U%-3d %-6s spont %5.1f Hz  BF %7.0f Hz  resp %6.1f sp/s  %-14s lat %5.1f ms  BW50 %4.2f oct  VS@BF %.2f\n', ...
            u, r.label, spontMean, r.bfHz, magnitude, ternary(responsive, 'responsive', 'not resp.'), ...
            latency, bw50, r.vsAtBF);
end
end

% ======================================================================
function y = smooth3(x)
x = x(:)';
if numel(x) < 3, y = x; return; end
valid=isfinite(x); z=x; z(~valid)=0;
w=[0.25 0.5 0.25];
y=conv([z(1) z z(end)],w,'valid')./conv(double([valid(1) valid valid(end)]),w,'valid');
y(~valid)=NaN;
end

function [a1, a2] = contiguous(mask, k)
a1 = k; a2 = k;
while a1 > 1 && mask(a1 - 1), a1 = a1 - 1; end
while a2 < numel(mask) && mask(a2 + 1), a2 = a2 + 1; end
end

function p = paired_t_p(d)
d = d(:); n = numel(d);
if n < 2, p = NaN; return; end
s = std(d);
if s == 0
    if mean(d) ~= 0, p = 0; else, p = 1; end
    return;
end
t = mean(d) / (s / sqrt(n));
p = 2 * (1 - tcdf(abs(t), n - 1));
end

function p = anova_p(y, g)
y = y(:); g = g(:);
ks = unique(g); k = numel(ks); N = numel(y);
if k < 2 || N <= k, p = NaN; return; end
m = mean(y); ssb = 0; ssw = 0;
for i = 1:k
    yi = y(g == ks(i));
    ssb = ssb + numel(yi) * (mean(yi) - m)^2;
    ssw = ssw + sum((yi - mean(yi)).^2);
end
if ssw == 0, p = double(ssb == 0); return; end
Fv = (ssb / (k - 1)) / (ssw / (N - k));
p = 1 - fcdf(Fv, k - 1, N - k);
end

function [lat, fsl] = estimate_latency(rel, O, spWin)
lat = NaN; fsl = NaN;
n = numel(rel);
if n == 0, return; end
edges = spWin(1):1:O.maxLatencyMs + 5;
c = zeros(1, numel(edges) - 1);
for t = 1:n
    x = rel{t}; x = x(x >= edges(1) & x < edges(end));
    if ~isempty(x)
        c = c + accumarray(floor(x(:) - edges(1)) + 1, 1, [numel(edges) - 1 1])';
    end
end
rate = conv(c, [1 1 1] / 3, 'same') / n * 1000;          % spikes/s, 3-ms smoothing
tc = edges(1:end-1) + 0.5;
pre = tc < 0;
m = mean(rate(pre)); s = std(rate(pre));
thr = max(m + O.latSdThr * s, m + 2 / (n * 0.003));      % at least 2 extra spikes in 3 ms
above = rate > thr & tc >= O.minLatencyMs & tc <= O.maxLatencyMs;
k = O.latConsecMs;
for i = 1:numel(above) - k + 1
    if all(above(i:i + k - 1)), lat = tc(i) - 0.5; break; end
end
fs = nan(n, 1);
for t = 1:n
    x = rel{t}; x = x(x >= O.minLatencyMs & x <= O.maxLatencyMs);
    if ~isempty(x), fs(t) = min(x); end
end
fs = fs(~isnan(fs));
if ~isempty(fs), fsl = median(fs); end
end

function r = psth_rate(rel, edges)
n = numel(rel);
c = zeros(1, numel(edges) - 1);
bw = edges(2) - edges(1);
for t = 1:n
    x = rel{t}; x = x(x >= edges(1) & x < edges(end));
    if ~isempty(x)
        c = c + accumarray(min(numel(edges) - 1, floor((x(:) - edges(1)) / bw) + 1), 1, [numel(edges) - 1 1])';
    end
end
r = c / max(n, 1) / (bw / 1000);
end

function s = ternary(c, a, b)
if c, s = a; else, s = b; end
end
