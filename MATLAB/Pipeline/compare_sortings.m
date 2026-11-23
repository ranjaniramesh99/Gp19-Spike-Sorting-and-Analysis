function C = compare_sortings(unitsA, unitsB, FS, O, fileName, namesAB)
% COMPARE_SORTINGS  How well two sortings agree, unit by unit.
% Agreement between unit a and unit b = matched / (nA + nB - matched),
% where a spike is matched if the other unit has a spike within
% O.matchTolMs. 1 = identical spike trains, 0 = no shared spikes.
% (Same accuracy score as used to benchmark sorters, e.g. SpikeForest.)
if nargin < 6, namesAB = {'main sorter', 'second sorter'}; end
tol = O.matchTolMs * FS / 1000;
nA = numel(unitsA); nB = numel(unitsB);
M = zeros(nA, nB);
for i = 1:nA
    a = unitsA(i).spikes(:);
    for j = 1:nB
        b = unitsB(j).spikes(:);
        m = sum(match_times(a, b, tol));
        M(i, j) = m / (numel(a) + numel(b) - m);
    end
end
[bestScore, bestB] = max(M, [], 2);
if nB == 0, bestScore = zeros(nA, 1); bestB = nan(nA, 1); end
C.M = M; C.bestB = bestB; C.bestScore = bestScore;

fprintf('Agreement with %s (best match per unit):\n', namesAB{2});
for i = 1:nA
    lab = '';
    if isfield(unitsA, 'label'), lab = unitsA(i).label; end
    fprintf('  U%-3d %-6s best match %s%-3d agreement %.2f\n', i, lab, 'B', bestB(i), bestScore(i));
end

if ~isempty(fileName) && nA > 0 && nB > 0
    fig = figure('Visible', 'off', 'Color', 'w', 'Position', [50 50 900 600]);
    imagesc(M, [0 1]); colorbar; colormap(flipud(gray));
    xlabel(sprintf('%s unit', namesAB{2})); ylabel(sprintf('%s unit', namesAB{1}));
    title('Spike-train agreement between sorters (1 = identical)');
    set(gca, 'YTick', 1:nA);
    if isfield(unitsA, 'label')
        yl = cell(nA, 1);
        for i = 1:nA, yl{i} = sprintf('U%d %s', i, unitsA(i).label); end
        set(gca, 'YTickLabel', yl);
    end
    save_figure(fig, fileName, O);
end
end
