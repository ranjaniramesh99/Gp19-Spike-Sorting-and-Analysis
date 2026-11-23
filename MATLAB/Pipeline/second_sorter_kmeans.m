function units2 = second_sorter_kmeans(X, sig, xs, ys, FS, O)
% SECOND_SORTER_KMEANS  An independent, simpler sorter for comparison (step 4):
% the per-channel approach from the course slides.
%   1. On each channel separately: nonlinear energy operator (NEO)
%      psi[n] = x[n]^2 - x[n-1]*x[n+1], threshold = O.neoC * mean(psi),
%      spike time = trough of x right after the crossing, 0.5 ms dead time.
%   2. Single-channel waveforms -> PCA (O.kmNPC components) -> k-means,
%      k = 1..O.kmMaxK chosen by mean silhouette (k = 1 if no k reaches
%      O.kmSilMin).
%   3. Across channels: a cluster that shares more than O.dupFrac of its
%      spikes (within O.mergeMs) with a larger-amplitude cluster on a channel
%      within O.mergeUm is the same neuron seen twice, and is dropped.
% Differs from the main sorter in detection (NEO vs amplitude), features
% (one channel vs a 10-site neighbourhood + position) and clustering
% (k-means + silhouette vs Gaussian mixture + BIC).
if nargin < 6, O = ana_defaults(); end
nR = size(X, 1); nS = size(X, 2);
xs = xs(:); ys = ys(:);
W = round(O.deadMs * FS / 1000);
tw = round(O.featMs(1) * FS / 1000):round(O.featMs(2) * FS / 1000) - 1;
h = 0.54 - 0.46 * cos(2 * pi * (0:4) / 4); h = h / sum(h);

cl = struct('site', {}, 'spikes', {}, 'amp', {});
for k = 1:nR
    x = double(X(k, :));
    psi = [0, x(2:end-1).^2 - x(1:end-2) .* x(3:end), 0];
    psi = conv(psi, h, 'same');
    on = find(diff([false, psi > O.neoC * mean(psi)]) == 1);
    on = on(on + min(tw) - W >= 1 & on + max(tw) + W <= nS);
    if numel(on) < O.minSpikes, continue; end
    idx = on(:) + (-W:W);                      % trough within +/- dead time
    [~, m] = min(x(idx), [], 2);
    pk = on(:) + m - 1 - W;
    keep = true(size(pk)); last = -Inf;
    for i = 1:numel(pk)
        if pk(i) - last < W, keep(i) = false; else, last = pk(i); end
    end
    pk = pk(keep);
    pk = pk(x(pk) < -2 * sig(k));              % negative-going spikes only
    if numel(pk) < O.minSpikes, continue; end

    Wf = double(reshape(extract_waveforms(X, pk, k, tw), numel(pk), []));
    [coeff, mu] = pca_basis(Wf, O.kmNPC);
    F = (Wf - mu) * coeff;
    lab = choose_kmeans(F, O);
    for c = unique(lab)'
        s = pk(lab == c);
        if numel(s) >= O.minSpikes
            cl(end+1) = struct('site', k, 'spikes', sort(s), 'amp', -median(x(s))); %#ok<AGROW>
        end
    end
end

% Cross-channel duplicates: keep the largest-amplitude version of each neuron
[~, o] = sort([cl.amp], 'descend');
cl = cl(o);
keepC = true(numel(cl), 1);
tol = O.mergeMs * FS / 1000;
for i = 1:numel(cl)
    for j = 1:i-1
        if ~keepC(j), continue; end
        if hypot(xs(cl(i).site) - xs(cl(j).site), ys(cl(i).site) - ys(cl(j).site)) > O.mergeUm, continue; end
        if mean(match_times(cl(i).spikes, cl(j).spikes, tol)) > O.dupFrac
            keepC(i) = false; break;
        end
    end
end
cl = cl(keepC);
units2 = struct('spikes', {cl.spikes}, 'home', {cl.site}, 'ampUv', {cl.amp});
fprintf('Second sorter (NEO + per-channel k-means): %d units\n', numel(units2));
end

function lab = choose_kmeans(F, O)
n = size(F, 1);
sub = round(linspace(1, n, min(n, 1500)));
Fs = F(sub, :);
Dm = sqrt(max(0, sum(Fs.^2, 2) + sum(Fs.^2, 2)' - 2 * (Fs * Fs')));
best = 1; bestSil = -Inf; lab = ones(n, 1);
for k = 2:O.kmMaxK
    if n < 20 * k, break; end
    [lk, C] = kmeans(F, k, 'Replicates', 3);
    s = mean_silhouette(Dm, lk(sub));
    if s > bestSil, bestSil = s; best = k; labBest = lk; end
end
if best > 1 && bestSil >= O.kmSilMin
    lab = labBest;
end
end

function s = mean_silhouette(Dm, lab)
n = numel(lab); sv = zeros(n, 1);
ks = unique(lab);
if numel(ks) < 2, s = -Inf; return; end
for i = 1:n
    same = lab == lab(i); same(i) = false;
    if ~any(same), sv(i) = 0; continue; end
    a = mean(Dm(i, same));
    b = Inf;
    for k = ks'
        if k == lab(i), continue; end
        b = min(b, mean(Dm(i, lab == k)));
    end
    sv(i) = (b - a) / max(a, b);
end
s = mean(sv);
end
