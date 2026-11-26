function [P, selU] = unit_crosscorr(units, TR, O)
% UNIT_CROSSCORR  Step 8: cross-correlograms (CCGs) for every pair of units
% whose label is in O.includeLabels, and identification of correlated pairs.
%
% Three kinds of correlation are tested:
%  1. Fast (millisecond) correlations on the whole recording. The expected
%     CCG is the observed CCG convolved with a partially hollow Gaussian
%     (sigma O.sabSigmaMs, hollow fraction O.sabHollow); each bin is tested
%     against Poisson with a continuity correction (Stark & Abeles 2009).
%     Bins within +/- O.fastWinMs are tested, Bonferroni-corrected.
%       peak at +1..+4 ms  -> putative excitatory connection A -> B
%       peak at -4..-1 ms  -> putative excitatory connection B -> A
%       peak within +/-1 ms -> synchrony (common input)
%       trough at 1-4 ms   -> putative inhibitory connection
%     For units whose peak sites are within the sorter's merge radius, bins
%     within +/- merge window are excluded: the sorter itself removes
%     near-coincident spikes there.
%  2. Correlation beyond the shared stimulus drive: raw trial CCG minus
%     the shift predictor (unit B taken from another repetition of the same
%     stimulus), summed within +/- O.broadWinMs, as a z-score.
%  3. Noise correlation r_sc: correlation of trial spike counts after
%     removing each stimulus' mean response.
if nargin < 3, O = ana_defaults(); end
haveTR = ~isempty(TR);
if haveTR && ~isstruct(TR), TR = table2struct(TR, 'ToScalar', true); end
if isfield(units, 'label')
    selU = find(ismember({units.label}, O.includeLabels));
else
    selU = 1:numel(units);
end
binS = O.ccgBinMs / 1000; maxS = O.ccgMaxLagMs / 1000;
kern = sab_kernel(O.sabSigmaMs / O.ccgBinMs, O.sabHollow);

% Trial-wise spikes for the shift predictor and noise correlations
if haveTR
    onset = TR.onsetSec(:); dur = TR.durMs(:); nTr = numel(onset);
    stim = TR.stimNum(:);
    partner = zeros(nTr, 1);                 % another repetition of the same stimulus
    for s = unique(stim)'
        idx = find(stim == s);
        if numel(idx)>1, partner(idx) = idx([2:end 1]); end
    end
    relT = cell(numel(units), 1); cnt = cell(numel(units), 1);
    for u = selU
        st = sort(units(u).spikeTimesSec(:));
        lo = count_le(st, onset - 1e-9) + 1;
        hi = count_le(st, onset + (dur + 100) / 1000);
        relT{u} = cell(nTr, 1); c = zeros(nTr, 1);
        for t = 1:nTr
            x = st(lo(t):hi(t)) - onset(t);
            relT{u}{t} = x;
            c(t) = sum(x >= O.respStartMs / 1000 & x < (dur(t) + O.respExtraMs) / 1000);
        end
        cnt{u} = zscore_within(c, stim);
    end
end

P = struct([]);
for ii = 1:numel(selU)
    for jj = ii + 1:numel(selU)
        i = selU(ii); j = selU(jj);
        a = units(i).spikeTimesSec(:); b = units(j).spikeTimesSec(:);
        [c, lags] = ccg_counts(a, b, binS, maxS);
        lam = conv_reflect(c, kern);
        pHi = 1 - poisscdf(c - 1, lam) - 0.5 * poisspdf(c, lam);
        pLo = poisscdf(c, lam) - 0.5 * poisspdf(c, lam);
        lagMs = lags * 1000;
        dist = NaN;
        if isfield(units, 'x'), dist = hypot(units(i).x - units(j).x, units(i).y - units(j).y); end
        test = abs(lagMs) <= O.fastWinMs + 1e-9;
        if ~isnan(dist) && dist <= O.mergeUm
            test = test & abs(lagMs) > O.mergeMs + 1e-9;
        end
        alphaB = O.ccgAlpha / max(1, 2*sum(test)*numel(selU)*(numel(selU)-1)/2);
        sigHi = test & pHi < alphaB;
        sigLo = test & pLo < alphaB;
        ex = c - lam;

        cls = 'none'; pkLag = NaN; pkEx = NaN; eff = NaN;
        z0 = find(abs(lagMs) < 1e-9);
        if any(sigHi)
            cand = find(sigHi);
            [~, m] = max(ex(cand)); pb = cand(m);
            pkLag = lagMs(pb); pkEx = ex(pb);
            [b1, b2] = contiguous_mask(sigHi, pb);
            if pkLag > 0, nPre = numel(a); else, nPre = numel(b); end
            eff = sum(ex(b1:b2)) / nPre;
            if abs(pkLag) <= O.syncLagMs + 1e-9
                cls = 'synchrony';
                if ~isempty(z0) && test(z0) && c(z0) > O.dupRatio * lam(z0)
                    cls = 'possible duplicate unit';
                end
            elseif abs(pkLag) >= O.monoLagMs(1) - 1e-9 && abs(pkLag) <= O.monoLagMs(2) + 1e-9
                if pkLag > 0
                    cls = sprintf('excitatory U%d->U%d', i, j);
                else
                    cls = sprintf('excitatory U%d->U%d', j, i);
                end
            else
                cls = 'fast correlation';
            end
        elseif any(sigLo & abs(lagMs) >= O.monoLagMs(1) - 1e-9 & abs(lagMs) <= O.monoLagMs(2) + 1e-9)
            cand = find(sigLo & abs(lagMs)>=O.monoLagMs(1)-1e-9 & abs(lagMs)<=O.monoLagMs(2)+1e-9);
            [~, m] = min(ex(cand)); pb = cand(m);
            pkLag = lagMs(pb); pkEx = ex(pb);
            if pkLag > 0
                cls = sprintf('inhibitory U%d->U%d', i, j);
            else
                cls = sprintf('inhibitory U%d->U%d', j, i);
            end
        end

        p = struct();
        p.i = ii; p.j = jj; p.ui = i; p.uj = j; p.dist = dist;
        p.nA = numel(a); p.nB = numel(b);
        p.lagMs = lagMs; p.cnt = c; p.lam = lam; p.pHi = pHi; p.pLo = pLo;
        p.test = test; p.sigHi = sigHi; p.sigLo = sigLo; p.alphaB = alphaB;
        p.class = cls; p.peakLagMs = pkLag; p.peakExcess = pkEx; p.efficacy = eff;

        % ---------- shift predictor and noise correlation ----------
        p.shiftLagMs = []; p.raw = []; p.shift = []; p.broadZ = NaN; p.broadSig = false;
        p.rsc = NaN; p.prsc = NaN;
        if haveTR && any(partner>0)
            sb = O.shiftBinMs / 1000;
            raw = 0; sh = 0;
            for t = find(partner>0)'
                [cr, sl] = ccg_counts(relT{i}{t}, relT{j}{t}, sb, maxS);
                cs = ccg_counts(relT{i}{t}, relT{j}{partner(t)}, sb, maxS);
                raw = raw + cr; sh = sh + cs;
            end
            p.shiftLagMs = sl * 1000; p.raw = raw; p.shift = sh;
            w = abs(p.shiftLagMs) <= O.broadWinMs;
            p.broadZ = sum(raw(w) - sh(w)) / sqrt(sum(sh(w)) + 1);
            p.broadSig = p.broadZ > O.broadZ;
            ci = cnt{i}(partner>0); cj = cnt{j}(partner>0);
            if numel(ci)>2 && std(ci) > 0 && std(cj) > 0
                cc = corrcoef(ci, cj); p.rsc = cc(1, 2);
                n = numel(ci);
                tt = p.rsc * sqrt((n - 2) / max(1e-12, 1 - p.rsc^2));
                p.prsc = 2 * (1 - tcdf(abs(tt), n - 2));
            end
        end
        if isempty(P), P = p; else, P(end+1) = p; end %#ok<AGROW>
    end
end
% Noise correlations: Bonferroni over pairs (many pairs -> some p<0.05 by chance)
for k = 1:numel(P)
    P(k).rscSig = ~isnan(P(k).prsc) && P(k).prsc < 0.05 / numel(P);
end
fprintf('Cross-correlograms: %d units, %d pairs\n', numel(selU), numel(P));
for k = 1:numel(P)
    if ~strcmp(P(k).class, 'none') || P(k).broadSig || P(k).rscSig
        fprintf('  U%d-U%d (%.0f um): %s', P(k).ui, P(k).uj, P(k).dist, P(k).class);
        if ~isnan(P(k).peakLagMs), fprintf(' at %.1f ms (efficacy %.3f)', P(k).peakLagMs, P(k).efficacy); end
        fprintf('; beyond-stimulus z = %.1f; r_sc = %.2f (p = %.3g)\n', P(k).broadZ, P(k).rsc, P(k).prsc);
    end
end
end

% ======================================================================
function k = sab_kernel(sigmaBins, hollow)
h = ceil(3 * sigmaBins);
x = -h:h;
k = exp(-x.^2 / (2 * sigmaBins^2));
k(h + 1) = k(h + 1) * (1 - hollow);
k = k / sum(k);
end

function y = conv_reflect(c, k)
h = (numel(k) - 1) / 2;
n = numel(c);
idx = [h+1:-1:2, 1:n, n-1:-1:n-h];
idx = min(max(idx, 1), n);
y = conv(c(idx), k, 'valid');
end

function [a1, a2] = contiguous_mask(mask, k)
a1 = k; a2 = k;
while a1 > 1 && mask(a1 - 1), a1 = a1 - 1; end
while a2 < numel(mask) && mask(a2 + 1), a2 = a2 + 1; end
end

function z = zscore_within(c, g)
z = zeros(size(c));
for s = unique(g)'
    k = g == s;
    v = c(k);
    if std(v) > 0, z(k) = (v - mean(v)) / std(v); end
end
end
