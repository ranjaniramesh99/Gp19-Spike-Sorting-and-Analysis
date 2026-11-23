function plot_quality_summary(units, O, fileName, dsName, agree)
% PLOT_QUALITY_SUMMARY  All units of one dataset on the key quality axes,
% coloured by label, with the single-unit criteria drawn in.
if nargin < 5, agree = []; end
q = [units.quality];
lab = {q.label};
cols = struct('single', [0.10 0.45 0.80], 'multi', [0.85 0.45 0.10], 'noise', [0.5 0.5 0.5]);
names = {'single', 'multi', 'noise'};
fig = figure('Visible', 'off', 'Color', 'w', 'Position', [50 50 1400 420]);

subplot(1, 4, 1); hold on;
for k = 1:3
    s = strcmp(lab, names{k});
    if any(s), plot([q(s).snr], [q(s).fpHill], 'o', 'MarkerFaceColor', cols.(names{k}), 'MarkerEdgeColor', 'none'); end
end
xl = xlim; yl = ylim;
plot([O.minSNR O.minSNR], [0 max(yl(2), O.maxFp * 1.5)], 'k:');
plot([0 max(xl(2), O.minSNR * 1.5)], [O.maxFp O.maxFp], 'k:');
xlabel('SNR'); ylabel('contamination (Hill)'); title('SNR vs refractory contamination');

subplot(1, 4, 2); hold on;
iso = [q.isoDist]; iso(isnan(iso)) = 0;
for k = 1:3
    s = strcmp(lab, names{k});
    if any(s), plot([q(s).snr], iso(s), 'o', 'MarkerFaceColor', cols.(names{k}), 'MarkerEdgeColor', 'none'); end
end
xl = xlim; plot(xl, [O.minIsoDist O.minIsoDist], 'k:');
xlabel('SNR'); ylabel('isolation distance (0 = undefined)'); title('Cluster isolation');

subplot(1, 4, 3); hold on;
for k = 1:3
    s = strcmp(lab, names{k});
    if any(s), plot([q(s).ampCutoff], [q(s).presence], 'o', 'MarkerFaceColor', cols.(names{k}), 'MarkerEdgeColor', 'none'); end
end
plot([O.maxAmpCutoff O.maxAmpCutoff], [0 1], 'k:'); plot([0 0.5], [O.minPresence O.minPresence], 'k:');
xlabel('est. fraction missed (amp cutoff)'); ylabel('presence ratio'); title('Completeness and stability');

subplot(1, 4, 4); hold on;
nCount = zeros(1, 3);
for k = 1:3, nCount(k) = sum(strcmp(lab, names{k})); end
for k = 1:3
    bar(k, nCount(k), 'FaceColor', cols.(names{k}));
end
set(gca, 'XTick', 1:3, 'XTickLabel', names);
title(sprintf('%s: %d units', dsName, numel(units))); ylabel('units');
if ~isempty(agree)
    s = strcmp(lab, 'single');
    xlabel(sprintf('singles confirmed by 2nd sorter: %d/%d', sum(agree(s) > 0.5), sum(s)));
end
save_figure(fig, fileName, O);
end
