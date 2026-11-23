function keep = sort_merge_events(t, c, a, xs, ys, P, FS)
% SORT_MERGE_EVENTS  Step 2: one spike reaches several nearby sites, so each
% detection is kept only if it is the most negative of all detections
% within P.mergeMs in time and P.mergeUm in space (spatiotemporal
% non-maximum suppression). t must be sorted ascending.
W = round(P.mergeMs * FS / 1000);
D = hypot(xs(:) - xs(:)', ys(:) - ys(:)') <= P.mergeUm;
n = numel(t); keep = true(n, 1); lo = 1; hi = 1;
for i = 1:n
    while t(lo) <= t(i) - W, lo = lo + 1; end
    if hi < i, hi = i; end
    while hi < n && t(hi + 1) < t(i) + W, hi = hi + 1; end
    ci = c(i); ai = a(i);
    for j = lo:hi
        if j ~= i && D(ci, c(j)) && (a(j) < ai || (a(j) == ai && j < i))
            keep(i) = false; break;
        end
    end
    if mod(i, 500000) == 0, fprintf('  %d / %d\n', i, n); end
end
end
