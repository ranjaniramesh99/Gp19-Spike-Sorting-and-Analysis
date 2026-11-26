function [t, c, a] = sort_detect(X, sig, P, FS)
% SORT_DETECT  Step 1 detection. On each site, find where the detection
% signal crosses the threshold; the spike time is the trough of the
% filtered signal within the dead time after the crossing, and further
% crossings within the dead time are ignored.
%   'amplitude': -x crosses P.kThr * sigma   (sigma = median(|x|)/0.6745)
%   'neo'      : nonlinear energy x[n]^2 - x[n-1]x[n+1] (smoothed) crosses
%                P.neoC * its mean
% Returns sample times t, site c and trough voltage a of every detection.
W = max(1, round(P.deadMs * FS / 1000));
nS = size(X, 2); nR = size(X, 1);
h = 0.54 - 0.46 * cos(2 * pi * (0:4) / 4); h = h / sum(h);    % 5-point Hamming
T = cell(nR, 1); C = T; A = T;
for k = 1:nR
    x = double(X(k, :));
    switch lower(P.detector)
        case 'amplitude'
            d = -x; thr = P.kThr * sig(k);
        case 'neo'
            psi = [0, x(2:end-1).^2 - x(1:end-2) .* x(3:end), 0];
            psi = conv(psi, h, 'same');
            d = psi; thr = P.neoC * mean(psi);
        otherwise
            error('Unknown detector %s', P.detector);
    end
    on = find(diff([false, d > thr]) == 1);
    on = on(on > P.pre + 1 & on + W + P.post < nS);   % room for a full snippet
    if isempty(on), continue; end
    idx = on(:) + (0:W-1);
    [~, m] = min(x(idx), [], 2);
    pk = on(:) + m - 1;
    keepK = true(size(pk)); last = -Inf;
    for i = 1:numel(pk)
        if pk(i) - last < W, keepK(i) = false; else, last = pk(i); end
    end
    pk = pk(keepK);
    T{k} = pk; C{k} = k * ones(size(pk)); A{k} = x(pk)';
end
t = vertcat(T{:}); c = vertcat(C{:}); a = vertcat(A{:});
end
