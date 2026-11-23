function [cnt, lags] = ccg_counts(a, b, binS, maxLagS, isAuto)
% CCG_COUNTS  Cross-correlogram counts between spike trains a and b.
%   cnt(k) = number of pairs with (b - a) in bin k; positive lag = b after a.
%   Bins are centred on lags = (-nb:nb)*binS, so one bin is centred on zero.
%   isAuto = true for an autocorrelogram (a == b): each spike's pairing
%   with itself is removed.
if nargin < 5, isAuto = false; end
a = sort(a(:)); b = sort(b(:));
nb = round(maxLagS / binS);
lags = (-nb:nb) * binS;
cnt = zeros(1, 2*nb + 1);
if isempty(a) || isempty(b), return; end
L = (nb + 0.5) * binS;
lo = count_le(b, a - L - binS*1e-6) + 1;     % first b >= a - L
hi = count_le(b, a + L);                     % last  b <= a + L
nPer = hi - lo + 1;
nPer(nPer < 0) = 0;
maxC = max(nPer);
ia = (1:numel(a))';
for k = 0:maxC-1
    sel = nPer > k;
    j = lo(sel) + k;
    i = ia(sel);
    if isAuto
        keep = j ~= i;
        j = j(keep); i = i(keep);
    end
    bi = round((b(j) - a(i)) / binS) + nb + 1;
    ok = bi >= 1 & bi <= 2*nb + 1;
    cnt = cnt + accumarray(bi(ok), 1, [2*nb + 1, 1])';
end
end
