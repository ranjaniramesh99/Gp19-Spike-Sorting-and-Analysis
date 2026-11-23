function [units, Q] = unit_quality(units, X, sig, xs, ys, FS, O, ev)
% UNIT_QUALITY  Step 4: quality metrics for every sorted unit, and a label
% 'single', 'multi' or 'noise' with the reasons.
%
%   units : struct array; each unit needs .spikes (sample indices into X)
%           or .spikeTimesSec together with O.t0 (time of sample 1, s)
%   X     : sites x samples filtered data (the same data the sorter used)
%   sig   : noise sigma of each site (uV);  xs, ys : site positions (um)
%   FS    : sampling rate (Hz);  O : options from ana_defaults
%   ev    : optional struct with fields t (sample) and c (home site) of ALL
%           detected events (step 2 output). If given, unsorted events also
%           count as "other spikes" for isolation distance / L-ratio.
%
% Metrics (per unit, in units(u).quality):
%   snr          template trough / noise sigma on the peak site
%   ampCV        spread of individual spike amplitudes (waveform consistency)
%   wfCorr       median correlation of single spikes with the template
%   decayRho     Spearman rho between distance from the peak site and
%                amplitude (spatial footprint should fall off: rho < 0)
%   spreadUm     amplitude-weighted spatial spread of the footprint
%   isiViolPct   % of inter-spike intervals shorter than O.refrMs
%   fpHill       contamination estimated from violations (Hill et al. 2011)
%   ampCutoff    fraction of spikes estimated lost below threshold
%   presence     fraction of O.presenceBinS bins containing spikes
%   isoDist      isolation distance (Schmitzer-Torbert et al. 2005)
%   lRatio       L-ratio (Schmitzer-Torbert et al. 2005)
%   nnDprime     separation from the most similar neighbouring unit (Fisher d')
if nargin < 7 || isempty(O), O = ana_defaults(); end
if nargin < 8, ev = []; end
nR = size(X, 1); nS = size(X, 2);
durS = nS / FS;
tw = round(O.waveMs(1) * FS / 1000):round(O.waveMs(2) * FS / 1000) - 1;
ftw = round(O.featMs(1) * FS / 1000):round(O.featMs(2) * FS / 1000) - 1;
xs = xs(:); ys = ys(:); sig = sig(:);
nU = numel(units);
D = hypot(xs - xs', ys - ys');

% ---------- spikes, templates and peak sites ----------
pk = zeros(nU, 1);
for u = 1:nU
    if isfield(units, 'spikes') && ~isempty(units(u).spikes)
        sp = units(u).spikes;
    else
        sp = round((units(u).spikeTimesSec - O.t0) * FS) + 1;
    end
    sp = unique(round(sp(:)));
    sp = sp(sp + min(tw) >= 1 & sp + max(tw) <= nS);
    units(u).spikes = sp;
    T = unit_template(X, sp, tw, 500);
    units(u).tmpl = T;
    [~, pk(u)] = min(min(T, [], 2));
end

Q = struct([]);
for u = 1:nU
    sp = units(u).spikes; N = numel(sp);
    T = units(u).tmpl; p = pk(u);
    q = struct();
    q.unit = u; q.nSpikes = N; q.rateHz = N / durS;
    q.peakSite = p; q.x = xs(p); q.y = ys(p);

    % ---------- amplitude and SNR ----------
    q.ampUv = -min(T(p, :));
    q.snr = q.ampUv / sig(p);
    win = -3:3;
    a = -min(extract_trace(X, p, sp, win), [], 2);       % per-spike trough size
    q.ampCV = std(a) / max(mean(a), eps);

    % ---------- waveform consistency ----------
    nbS = nearest_sites(D, p, O.nNeighQ);
    sub = sp(round(linspace(1, N, min(N, 1000))));
    W = extract_waveforms(X, sub, nbS, tw);
    Tn = T(nbS, :);
    Wf = flat(W);
    tv = Tn(:)' - mean(Tn(:));
    Wc = Wf - mean(Wf, 2);
    r = (Wc * tv') ./ (sqrt(sum(Wc.^2, 2)) * norm(tv) + eps);
    q.wfCorr = median(r);

    % ---------- spatial footprint ----------
    ptp = max(T, [], 2) - min(T, [], 2);
    near = D(:, p) <= O.decayRadiusUm;          % sites where a real spike is still visible
    q.decayRho = spearman(D(near, p), ptp(near));
    w = ptp.^2;
    cx = sum(w .* xs) / sum(w); cy = sum(w .* ys) / sum(w);
    q.cx = cx; q.cy = cy;
    q.spreadUm = sqrt(sum(w .* ((xs - cx).^2 + (ys - cy).^2)) / sum(w));
    q.nSitesHalf = sum(ptp >= 0.5 * max(ptp));

    % ---------- ISI and refractory violations ----------
    isi = diff(sp) / FS * 1000;
    nViol = sum(isi < O.refrMs);
    q.nViol = nViol;
    q.isiViolPct = 100 * nViol / max(1, numel(isi));
    q.fpHill = hill_fp(nViol, N, durS, O.refrMs / 1000, O.censorMs / 1000);

    % ---------- missed spikes and stability ----------
    q.ampCutoff = amplitude_cutoff(a);
    nb = max(1, floor(durS / O.presenceBinS));
    cnt = accumarray(min(nb, floor((sp - 1) / FS / (durS / nb)) + 1), 1, [nb 1]);
    q.presence = mean(cnt > 0);
    third = max(1, floor(N / 3));
    q.ampDrift = (median(a(end-third+1:end)) - median(a(1:third))) / max(median(a), eps);

    % ---------- isolation distance and L-ratio ----------
    nbF = nearest_sites(D, p, O.nNeighQ);
    nUs = min(N, O.maxUnitSpikes);
    frac = nUs / N;
    spU = sp(round(linspace(1, N, nUs)));
    if ~isempty(ev)
        cand = ev.t(D(ev.c, p) <= O.isoRadiusUm);
        cand = cand(~match_times(cand, sp, O.censorMs * FS / 1000));
    else
        cand = [];
        for v = 1:nU
            if v ~= u && D(pk(v), p) <= 1.5 * O.isoRadiusUm
                cand = [cand; units(v).spikes(:)]; %#ok<AGROW>
            end
        end
        cand = cand(~match_times(cand, sp, O.censorMs * FS / 1000));
    end
    cand = sort(cand(:));
    nO = min(numel(cand), min(O.maxOtherSpikes, ceil(numel(cand) * frac)));
    if nO > 0, spO = cand(round(linspace(1, numel(cand), nO))); else, spO = []; end
    Fu = flat(extract_waveforms(X, spU, nbF, ftw));
    Fo = flat(extract_waveforms(X, spO, nbF, ftw));
    [coeff, mu] = pca_basis([Fu; Fo], O.nFeat);
    Pu = (Fu - mu) * coeff;
    Po = (Fo - mu) * coeff;
    q.nOther = size(Po, 1);
    q.isoDist = NaN; q.lRatio = NaN;
    if size(Pu, 1) > size(Pu, 2) + 2
        mu_u = mean(Pu, 1);
        C = cov(Pu); C = C + 1e-6 * trace(C) / size(C, 1) * eye(size(C, 1));
        if ~isempty(Po)
            d2 = sum(((Po - mu_u) / C) .* (Po - mu_u), 2);
            d2 = sort(d2);
            if numel(d2) >= size(Pu, 1), q.isoDist = d2(size(Pu, 1)); end
            q.lRatio = sum(1 - chi2cdf(d2, size(Pu, 2))) / size(Pu, 1);
        end
    end

    % ---------- separation from neighbouring units ----------
    q.nnDprime = NaN; q.nnUnit = NaN;
    for v = 1:nU
        if v == u || D(pk(v), p) > O.isoRadiusUm, continue; end
        sv = units(v).spikes; sv = sv(round(linspace(1, numel(sv), min(numel(sv), O.maxUnitSpikes))));
        Wv = extract_waveforms(X, sv, nbF, ftw);
        Pv = (flat(Wv) - mu) * coeff;
        dp = fisher_dprime(Pu, Pv);
        if isnan(q.nnDprime) || dp < q.nnDprime, q.nnDprime = dp; q.nnUnit = v; end
    end

    % ---------- label ----------
    fails = {};
    if q.snr < O.minSNR, fails{end+1} = sprintf('SNR %.1f < %g', q.snr, O.minSNR); end %#ok<AGROW>
    if q.fpHill > O.maxFp, fails{end+1} = sprintf('contamination %.2f > %g', q.fpHill, O.maxFp); end %#ok<AGROW>
    if ~isnan(q.isoDist) && q.isoDist < O.minIsoDist
        fails{end+1} = sprintf('isolation distance %.1f < %g', q.isoDist, O.minIsoDist); %#ok<AGROW>
    end
    if q.ampCutoff > O.maxAmpCutoff, fails{end+1} = sprintf('amplitude cutoff %.2f > %g', q.ampCutoff, O.maxAmpCutoff); end %#ok<AGROW>
    if q.presence < O.minPresence, fails{end+1} = sprintf('presence %.2f < %g', q.presence, O.minPresence); end %#ok<AGROW>
    if q.decayRho > O.maxDecayRho, fails{end+1} = sprintf('footprint rho %.2f > %g', q.decayRho, O.maxDecayRho); end %#ok<AGROW>
    if q.snr < O.noiseSNR || q.decayRho > O.noiseRho
        q.label = 'noise';
    elseif isempty(fails)
        q.label = 'single';
    else
        q.label = 'multi';
    end
    if isempty(fails), q.reasons = 'passes all criteria'; else, q.reasons = strjoin(fails, '; '); end
    if isnan(q.isoDist), q.reasons = [q.reasons '; isolation distance not defined (few neighbouring events)']; end

    % ---------- data kept for the unit card ----------
    q.plot.a = a; q.plot.tSec = (sp - 1) / FS;
    q.plot.wf = squeeze(double(extract_trace(X, p, sp(round(linspace(1, N, min(N, 100)))), tw)));
    q.plot.tw = tw;
    q.plot.Pu = Pu(1:min(end, 2000), 1:min(2, end));
    q.plot.Po = Po(1:min(end, 4000), 1:min(2, end));

    units(u).quality = q;
    units(u).label = q.label;
    units(u).labelReasons = q.reasons;
    units(u).home = p; units(u).x = xs(p); units(u).y = ys(p);
    if isfield(O, 't0') && (~isfield(units, 'spikeTimesSec') || isempty(units(u).spikeTimesSec))
        units(u).spikeTimesSec = O.t0 + (sp - 1) / FS;   % same clock as the TTL events
    end
    if isempty(Q), Q = q; else, Q(end+1) = q; end %#ok<AGROW>
    fprintf('  U%-3d %-6s n=%-6d SNR %5.1f  contam %.2f  isoDist %6.1f  ampCut %.2f  presence %.2f  rho %5.2f\n', ...
            u, q.label, N, q.snr, q.fpHill, q.isoDist, q.ampCutoff, q.presence, q.decayRho);
end
end

% ======================================================================
function V = extract_trace(X, site, sp, win)
nS = size(X, 2);
sp = min(max(sp(:), 1 - min(win)), nS - max(win));
V = double(X(site, sp + win(:)'));
V = reshape(V, numel(sp), numel(win));
end

function F = flat(W)
% nSpikes x nSites x nT -> nSpikes x (nSites*nT), keeping the shape when empty
F = reshape(double(W), size(W, 1), size(W, 2) * size(W, 3));
end

function nb = nearest_sites(D, p, n)
[~, o] = sort(D(:, p));
nb = o(1:min(n, numel(o)));
end

function rho = spearman(x, y)
if numel(x) < 3, rho = NaN; return; end
c = corrcoef(rank_ties(x), rank_ties(y));
rho = c(1, 2);
end

function r = rank_ties(x)
x = x(:);
[s, o] = sort(x);
r = zeros(size(x));
r(o) = 1:numel(x);
k = 1;
while k <= numel(s)
    j = k;
    while j < numel(s) && s(j + 1) == s(k), j = j + 1; end
    if j > k, r(o(k:j)) = (k + j) / 2; end
    k = j + 1;
end
end

function f = hill_fp(nViol, N, T, tr, tc)
% Hill et al. (2011): violations r = 2 (tr - tc) N^2 f (1 - f) / T
if N < 2 || nViol == 0, f = 0; return; end
k = nViol * T / (2 * (tr - tc) * N^2);
if k >= 0.25
    f = 0.5;                        % more than 50% contaminated
else
    f = (1 - sqrt(1 - 4 * k)) / 2;
end
end

function frac = amplitude_cutoff(a)
% Fraction of the amplitude distribution missing below threshold, estimated
% by assuming the distribution is symmetric about its peak (as in the Allen
% Institute quality metrics, Siegle et al. 2021).
a = a(:);
if numel(a) < 50, frac = NaN; return; end
nb = 100;
edges = linspace(min(a), max(a), nb + 1);
bw = edges(2) - edges(1);
if bw <= 0, frac = NaN; return; end
idx = min(nb, floor((a - edges(1)) / bw) + 1);
pdf = accumarray(idx, 1, [nb 1])' / numel(a) / bw;
g = exp(-((-6:6).^2) / (2 * 2^2)); g = g / sum(g);
pdf = conv(pdf, g, 'same');
[~, pkI] = max(pdf);
[~, G] = min(abs(pdf(pkI:end) - pdf(1)));
G = G + pkI - 1;
frac = min(0.5, sum(pdf(G:end)) * bw);
end

function dp = fisher_dprime(A, B)
if size(A, 1) < 3 || size(B, 1) < 3, dp = NaN; return; end
Cw = cov(A) + cov(B);
Cw = Cw + 1e-6 * trace(Cw) / size(Cw, 1) * eye(size(Cw, 1));
w = Cw \ (mean(B, 1) - mean(A, 1))';
pa = A * w; pb = B * w;
dp = abs(mean(pb) - mean(pa)) / sqrt((var(pa) + var(pb)) / 2);
end
