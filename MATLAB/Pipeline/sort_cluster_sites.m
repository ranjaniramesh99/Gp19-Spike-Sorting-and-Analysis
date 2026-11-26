function [clusters, siteInfo] = sort_cluster_sites(X, t, c, xs, ys, sig, P)
% SORT_CLUSTER_SITES  Step 3: cluster the events of each home site.
%   Features: waveforms on the home site + its P.nNeigh-1 nearest sites
%   (concatenated) -> P.nPC principal components, plus (P.usePosition) each
%   spike's amplitude-weighted position on the probe, scaled to the spread
%   of PC1 times P.posWeight.
%   Clustering: Gaussian mixture with 1..P.maxK components, chosen by BIC.
%   A component much broader than the site's largest one
%   (P.noiseSpreadRatio) is labelled unsorted (overlapping spikes, noise).
%   Clusters with no dip between them are merged back (sort_split_merge).
xs = xs(:); ys = ys(:); sig = sig(:);
dist = hypot(xs - xs', ys - ys');
[~, order] = sort(dist, 2);
nb = order(:, 1:min(P.nNeigh, size(order, 2)));
nR = size(X, 1);
tw = -P.pre:(P.post - 1); L = numel(tw);
haveStatset = exist('statset', 'file') > 0;     % MATLAB: yes; Octave: no
cHome = {}; cSpk = {};
siteInfo = struct('site', {}, 'score', {}, 'pos', {}, 'label', {}, 'nClust', {}, 'nUnsorted', {}, 'nMerged', {});
for h = 1:nR
    sel = find(c == h);
    if numel(sel) < P.minSpikes, continue; end
    idx = t(sel) + tw;                                   % nEvents x L sample indices
    W = zeros(numel(sel), L * size(nb, 2), 'single');
    for k = 1:size(nb, 2)
        W(:, (k-1)*L + (1:L)) = X(nb(h, k) + (idx - 1) * nR);
    end
    [coeff, mu] = pca_basis(W, min(P.nPC, size(W, 2)));
    score = (double(W) - mu) * coeff;
    Fall = score; pos = [];
    if P.usePosition
        nbS = nb(h, :);
        tr = max(1,P.pre+1-5):min(L,P.pre+1+5);                         % samples around the trough
        depth = zeros(numel(sel), numel(nbS));
        for k = 1:numel(nbS)
            depth(:, k) = -min(W(:, (k-1)*L + tr), [], 2);
        end
        wts = max(0, depth - 2 * sig(nbS)');             % ignore sites at noise level
        wts(sum(wts, 2) == 0, 1) = 1;
        wts = wts ./ sum(wts, 2);
        pos = [wts * xs(nbS), wts * ys(nbS)];            % amplitude-weighted centre
        s = P.posWeight * std(score(:, 1)) / (mean(std(pos, 0, 1)) + eps);
        Fall = [score, (pos - mean(pos, 1)) * s];
    end
    nFit = min(size(Fall, 1), P.maxFit);
    F = Fall(randperm(size(Fall, 1), nFit), :);
    reg = max(1e-9, 1e-3 * mean(var(F)));
    best = []; bestBIC = Inf;
    for k = 1:P.maxK
        if nFit < 20 * k, break; end
        try
            if haveStatset
                gm = fitgmdist(F, k, 'CovarianceType', 'full', 'RegularizationValue', reg, ...
                               'Replicates', 3, 'Options', statset('MaxIter', 500));
            else
                gm = fitgmdist(F, k, 'CovarianceType', 'full', 'RegularizationValue', reg, ...
                               'Replicates', 3);
            end
            if gm.Converged && gm.BIC < bestBIC, best = gm; bestBIC = gm.BIC; end
        catch
        end
    end
    if isempty(best)
        warning('Site %d: no converged GMM; events left unsorted.',h);
        lab = zeros(size(Fall,1),1);
    else, lab = cluster(best, Fall); end
    lab = lab(:);
    if ~isempty(best) && best.NumComponents > 1
        spread = zeros(best.NumComponents, 1);
        for j = 1:best.NumComponents
            spread(j) = sqrt(exp(mean(log(eig(best.Sigma(:, :, j))))));
        end
        [~, ref] = max(best.ComponentProportion);        % the site's main cluster
        lab(ismember(lab, find(spread > P.noiseSpreadRatio * spread(ref)))) = 0;
    end
    nMerged = 0;
    if P.mergeUnimodal
        [lab, nMerged] = sort_split_merge(Fall, lab, P);
    end
    nC = numel(setdiff(unique(lab), 0)); nUns = sum(lab == 0);
    siteInfo(end+1) = struct('site', h, 'score', score(:, 1:min(3, end)), 'pos', pos, ...
                             'label', lab, 'nClust', nC, 'nUnsorted', nUns, 'nMerged', nMerged); %#ok<AGROW>
    for k = setdiff(unique(lab), 0)'
        s = sel(lab == k);
        if numel(s) >= P.minSpikes
            cHome{end+1} = h; cSpk{end+1} = sort(t(s)); %#ok<AGROW>
        end
    end
    fprintf('  site %2d: %6d events -> %d clusters, %d unsorted, %d split(s) merged\n', ...
            h, numel(sel), nC, nUns, nMerged);
end
clusters = struct('home', cHome, 'spikes', cSpk);
end
