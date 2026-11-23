function T = compare_datasets(RS, US, PS, names, O, fileName, useLabels)
% COMPARE_DATASETS  Side-by-side comparison of the two datasets.
%   RS : cell array of response structs R (one per dataset)
%   US : cell array of unit structs (with .label)
%   PS : cell array of pair structs from unit_crosscorr
% Prints a table (counts, medians [IQR], Mann-Whitney p) and saves a figure.
if nargin < 7, useLabels = {'single'}; end
nD = numel(RS);
props = {'bfHz', 'latencyMs', 'magnitude', 'bw50Oct', 'spontRate'};
pname = {'BF (kHz)', 'latency (ms)', 'response (spikes/s)', 'BW50 (oct)', 'spontaneous (spikes/s)'};
vals = cell(nD, numel(props));
counts = zeros(nD, 7);
for d = 1:nD
    R = RS{d}; U = US{d};
    lab = {U.label};
    k = ismember({R.label}, useLabels) & [R.responsive];
    for p = 1:numel(props)
        v = [R(k).(props{p})];
        if strcmp(props{p}, 'bfHz'), v = v / 1000; end
        vals{d, p} = v(~isnan(v));
    end
    nPL = sum(~isnan([R(ismember({R.label}, useLabels)).vsBest]));
    nCorr = 0;
    if ~isempty(PS{d}), nCorr = sum(~strcmp({PS{d}.class}, 'none')); end
    counts(d, :) = [numel(U), sum(strcmp(lab, 'single')), sum(strcmp(lab, 'multi')), ...
                    sum(strcmp(lab, 'noise')), sum(k), nPL, nCorr];
end

fprintf('\n===== Dataset comparison (%s units) =====\n', strjoin(useLabels, '/'));
cn = {'units', 'single', 'multi', 'noise', 'responsive', 'phase-locked', 'correlated pairs'};
fprintf('%-18s', ''); fprintf('%14s', names{:}); fprintf('\n');
for c = 1:numel(cn)
    fprintf('%-18s', cn{c}); fprintf('%14d', counts(:, c)); fprintf('\n');
end
T.counts = counts; T.countNames = cn; T.p = nan(1, numel(props));
for p = 1:numel(props)
    fprintf('%-18s', pname{p});
    for d = 1:nD
        v = vals{d, p};
        if isempty(v), fprintf('%14s', '-'); else
            fprintf('%14s', sprintf('%.3g [%.3g-%.3g]', median(v), prctile_simple(v, 25), prctile_simple(v, 75)));
        end
    end
    if nD == 2 && numel(vals{1, p}) >= 3 && numel(vals{2, p}) >= 3
        T.p(p) = ranksum_p(vals{1, p}, vals{2, p});
        fprintf('   Mann-Whitney p = %.3g', T.p(p));
    end
    fprintf('\n');
end
T.vals = vals; T.props = props;

fig = figure('Visible', 'off', 'Color', 'w', 'Position', [50 50 1500 420]);
cols = [0.1 0.45 0.8; 0.85 0.45 0.1; 0.2 0.6 0.3];
for p = 1:numel(props)
    subplot(1, numel(props) + 1, p); hold on;
    for d = 1:nD
        v = vals{d, p};
        if isempty(v), continue; end
        jx = d + 0.15 * (rand(size(v)) - 0.5) * 2;
        plot(jx, v, 'o', 'MarkerFaceColor', cols(d, :), 'MarkerEdgeColor', 'none', 'MarkerSize', 5);
        plot([d - 0.3 d + 0.3], [median(v) median(v)], 'k-', 'LineWidth', 2);
    end
    if strcmp(props{p}, 'bfHz'), set(gca, 'YScale', 'log'); end
    set(gca, 'XTick', 1:nD, 'XTickLabel', names); xlim([0.4 nD + 0.6]);
    ylabel(pname{p});
    if ~isnan(T.p(p)), title(sprintf('p = %.3g', T.p(p))); end
end
subplot(1, numel(props) + 1, numel(props) + 1);
bar(counts(:, [2 3 5 6])');
set(gca, 'XTickLabel', {'single', 'multi', 'resp', 'lock'});
legend(names, 'Location', 'northeast'); ylabel('units'); title('Counts');
save_figure(fig, fileName, O);
end

function q = prctile_simple(v, p)
v = sort(v(:)); n = numel(v);
if n == 1, q = v; return; end
pos = 1 + (n - 1) * p / 100;
lo = floor(pos); hi = ceil(pos);
q = v(lo) + (pos - lo) * (v(hi) - v(lo));
end

function p = ranksum_p(x, y)
% Mann-Whitney U test, normal approximation with tie correction
x = x(:); y = y(:); n1 = numel(x); n2 = numel(y);
r = rank_avg([x; y]);
U = sum(r(1:n1)) - n1 * (n1 + 1) / 2;
N = n1 + n2;
[~, ~, g] = unique([x; y]);
t = accumarray(g, 1);
sd = sqrt(n1 * n2 / 12 * ((N + 1) - sum(t.^3 - t) / (N * (N - 1))));
if sd == 0, p = 1; return; end
z = (U - n1 * n2 / 2) / sd;
p = erfc(abs(z) / sqrt(2));
end

function r = rank_avg(x)
[s, o] = sort(x(:));
r = zeros(size(s));
r(o) = 1:numel(s);
k = 1;
while k <= numel(s)
    j = k;
    while j < numel(s) && s(j + 1) == s(k), j = j + 1; end
    if j > k, r(o(k:j)) = (k + j) / 2; end
    k = j + 1;
end
end
