function f = kde_normal(x, g)
% KDE_NORMAL  Gaussian kernel density of the samples x, evaluated at g.
% Bandwidth = sigma * (4 / (3n))^(1/5) with sigma = median absolute
% deviation / 0.6745: the same default as MATLAB's ksdensity, written out
% so the code runs without it (and in Octave).
x = x(:); g = g(:)'; n = numel(x);
sig = median(abs(x - median(x))) / 0.6745;
if sig <= 0, sig = std(x); end
if sig <= 0, sig = 1; end
h = sig * (4 / (3 * n))^(1 / 5);
f = zeros(size(g));
for s = 1:5000:n                       % in chunks, to bound memory
    xi = x(s:min(n, s + 4999));
    f = f + sum(exp(-0.5 * ((g - xi) / h).^2), 1);
end
f = f / (n * h * sqrt(2 * pi));
end
