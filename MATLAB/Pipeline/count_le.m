function n = count_le(b, q)
% COUNT_LE  For sorted vector b, the number of elements <= each value in q.
b = b(:); q = q(:);
if isempty(b), n = zeros(size(q)); return; end
[~, bin] = histc(q, [-Inf; b; Inf]);
n = bin - 1;
n(q == Inf) = numel(b);
end
