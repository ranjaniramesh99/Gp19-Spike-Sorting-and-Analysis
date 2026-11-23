function [W, ok] = extract_waveforms(X, spikes, sites, tw)
% EXTRACT_WAVEFORMS  Snippets of filtered data around spikes.
%   X      : sites x samples filtered data
%   spikes : sample indices of the spikes
%   sites  : rows of X to extract
%   tw     : sample offsets, e.g. -20:39
%   W      : nSpikes x nSites x numel(tw) (single); ok marks spikes kept
%            (spikes too close to the recording edges are dropped)
nR = size(X, 1); nS = size(X, 2);
spikes = round(spikes(:));
ok = spikes + min(tw) >= 1 & spikes + max(tw) <= nS;
sp = spikes(ok);
idx = sp + tw(:)';                          % nSpk x nT sample indices
W = zeros(numel(sp), numel(sites), numel(tw), 'single');
for k = 1:numel(sites)
    W(:, k, :) = reshape(X(sites(k) + (idx - 1) * nR), numel(sp), 1, numel(tw));
end
end
