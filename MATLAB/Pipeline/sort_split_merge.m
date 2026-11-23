function [lab, nMerged] = sort_split_merge(F, lab, P)
% SORT_SPLIT_MERGE  Undo split errors on one site. Each round, every pair of
% clusters is projected onto the axis that best separates them (Fisher
% discriminant); if the combined distribution has no real dip (valley/peak
% above P.unimodalRatio) they are one population, and the pair with the
% shallowest dip is merged. Repeats until every remaining pair has a dip.
% Label 0 (unsorted) is never merged.
nMerged = 0;
while true
    ks = setdiff(unique(lab), 0)';
    bestR = 0; bi = 0; bj = 0;
    for i = 1:numel(ks)
        for j = i+1:numel(ks)
            r = valley_ratio(F(lab == ks(i), :), F(lab == ks(j), :));
            if r > bestR, bestR = r; bi = ks(i); bj = ks(j); end
        end
    end
    if bi == 0 || bestR <= P.unimodalRatio, break; end
    lab(lab == bj) = bi; nMerged = nMerged + 1;
end
end

function r = valley_ratio(a, b)
% r near 1: no dip (one population); r near 0: a clean gap (two populations)
d = size(a, 2);
if size(a, 1) < d + 2 || size(b, 1) < d + 2, r = 0; return; end
Cw = cov(a) + cov(b);
w = (Cw + 1e-6 * mean(diag(Cw)) * eye(d)) \ (mean(b, 1) - mean(a, 1))';
pa = a * w; pb = b * w; x = [pa; pb];
g = linspace(min(x), max(x), 256);
f = kde_normal(x, g);
ma = median(pa); mb = median(pb);
in = find(g >= min(ma, mb) & g <= max(ma, mb));
if isempty(in), r = 1; return; end
[fv, iv] = min(f(in)); iv = in(iv);
r = fv / min(max(f(1:iv)), max(f(iv:end)));
end
