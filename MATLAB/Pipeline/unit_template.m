function T = unit_template(X, spikes, tw, nMax)
% UNIT_TEMPLATE  Mean waveform of a unit on every site (sites x numel(tw)).
% Uses at most nMax spikes, evenly spaced through the recording, so the
% result is reproducible and reflects the whole recording.
if nargin < 4, nMax = 500; end
spikes = spikes(:);
if numel(spikes) > nMax
    spikes = spikes(round(linspace(1, numel(spikes), nMax)));
end
W = extract_waveforms(X, spikes, 1:size(X, 1), tw);
if isempty(W)
    T = zeros(size(X, 1), numel(tw));
else
    T = double(reshape(mean(W, 1), size(X, 1), numel(tw)));
end
end
