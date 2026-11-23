function matched = match_times(a, b, tol)
% MATCH_TIMES  For each time in a, true if some time in b lies within tol.
% a, b: vectors (any order, same units as tol).
a = a(:); b = unique(b(:));
matched = false(size(a));
if isempty(a) || isempty(b), return; end
if numel(b) == 1
    matched = abs(a - b) <= tol;
    return;
end
nn = interp1(b, b, a, 'nearest', 'extrap');
matched = abs(nn - a) <= tol;
end
