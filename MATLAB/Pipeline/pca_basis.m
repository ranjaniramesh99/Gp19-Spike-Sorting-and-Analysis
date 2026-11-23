function [coeff, mu] = pca_basis(F, k)
% PCA_BASIS  Top-k principal axes of the rows of F (eigenvectors of the
% covariance), so other data can be projected with (Y - mu) * coeff.
F = double(F);
mu = mean(F, 1);
Fc = F - mu;
C = (Fc' * Fc) / max(1, size(F, 1) - 1);
C = (C + C') / 2;
[V, D] = eig(C);
[~, o] = sort(diag(D), 'descend');
coeff = V(:, o(1:min(k, size(V, 2))));
end
