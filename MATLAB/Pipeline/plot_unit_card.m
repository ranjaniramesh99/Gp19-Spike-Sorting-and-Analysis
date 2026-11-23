function plot_unit_card(unit, u, xs, ys, FS, O, fileName, dsName)
% PLOT_UNIT_CARD  One figure per unit summarising the step 4 evidence:
% footprint, single spikes, ISI, autocorrelogram, amplitude over time,
% amplitude distribution, feature space, and the metrics with the label.
if nargin < 8, dsName = ''; end
q = unit.quality; T = unit.tmpl; p = q.peakSite;
xs = xs(:); ys = ys(:);
tms = q.plot.tw / FS * 1000;
col = label_color(q.label);
fig = figure('Visible', 'off', 'Color', 'w', 'Position', [50 50 1400 650]);

% 1. Footprint
subplot(2, 4, 1); hold on;
sel = find(hypot(xs - xs(p), ys - ys(p)) <= 60);
sc = 12 / max(abs(T(:)));
hx = linspace(-8, 8, size(T, 2));
for s = sel'
    plot(xs(s) + hx, ys(s) + T(s, :) * sc, 'Color', col, 'LineWidth', 1.2);
end
plot(xs(sel), ys(sel), '.', 'Color', [0.6 0.6 0.6]);
axis equal; xlabel('x (\mum)'); ylabel('depth y (\mum)');
title('Spatial footprint (template)');

% 2. Single spikes on the peak site
subplot(2, 4, 2); hold on;
plot(tms, q.plot.wf', 'Color', [0.75 0.75 0.75]);
plot(tms, T(p, :), 'Color', col, 'LineWidth', 2);
xlabel('Time (ms)'); ylabel('\muV'); title(sprintf('Peak site: %d spikes + template', size(q.plot.wf, 1)));

% 3. ISI histogram
subplot(2, 4, 3); hold on;
isi = diff(sort(q.plot.tSec)) * 1000;
edges = 0:0.5:20;
c = accumarray(min(numel(edges) - 1, floor(isi(isi < 20) / 0.5) + 1), 1, [numel(edges) - 1 1]);
bar(edges(1:end-1) + 0.25, c, 1, 'FaceColor', col, 'EdgeColor', 'none');
yl = ylim; plot([O.refrMs O.refrMs], yl, 'r--');
xlabel('ISI (ms)'); ylabel('count');
title(sprintf('ISI < %.1f ms: %.2f%%', O.refrMs, q.isiViolPct));

% 4. Autocorrelogram
subplot(2, 4, 4);
[cnt, lags] = ccg_counts(q.plot.tSec, q.plot.tSec, 1e-3, 0.05, true);
bar(lags * 1000, cnt / (numel(q.plot.tSec) * 1e-3), 1, 'FaceColor', col, 'EdgeColor', 'none');
xlabel('Lag (ms)'); ylabel('rate (spikes/s)'); title('Autocorrelogram');

% 5. Amplitude over time
subplot(2, 4, 5);
plot(q.plot.tSec, q.plot.a, '.', 'Color', col, 'MarkerSize', 3);
xlabel('Time (s)'); ylabel('trough (\muV)'); title(sprintf('Amplitude over time (presence %.2f)', q.presence));

% 6. Amplitude distribution
subplot(2, 4, 6);
a = q.plot.a;
e = linspace(min(a), max(a), 61);
c = accumarray(min(60, floor((a - e(1)) / max(e(2) - e(1), eps)) + 1), 1, [60 1]);
bar(e(1:end-1) + (e(2) - e(1)) / 2, c, 1, 'FaceColor', col, 'EdgeColor', 'none');
xlabel('trough (\muV)'); ylabel('count');
title(sprintf('Amplitudes: est. %.0f%% missed', 100 * q.ampCutoff));

% 7. Feature space
subplot(2, 4, 7); hold on;
if ~isempty(q.plot.Po), plot(q.plot.Po(:, 1), q.plot.Po(:, end), '.', 'Color', [0.7 0.7 0.7], 'MarkerSize', 3); end
plot(q.plot.Pu(:, 1), q.plot.Pu(:, end), '.', 'Color', col, 'MarkerSize', 4);
xlabel('PC1'); ylabel('PC2'); title('Unit (colour) vs nearby events (grey)');

% 8. Metrics
subplot(2, 4, 8); axis off;
lines_ = {sprintf('%s  Unit %d:  %s', dsName, u, upper(q.label)), ...
          sprintf('n = %d spikes, %.1f Hz', q.nSpikes, q.rateHz), ...
          sprintf('peak site %d (x=%.0f, y=%.0f um)', p, q.x, q.y), ...
          sprintf('SNR %.1f   amplitude %.0f uV', q.snr, q.ampUv), ...
          sprintf('amp CV %.2f   waveform r %.2f', q.ampCV, q.wfCorr), ...
          sprintf('footprint rho %.2f   spread %.0f um', q.decayRho, q.spreadUm), ...
          sprintf('ISI viol %.2f%%   contamination %.2f', q.isiViolPct, q.fpHill), ...
          sprintf('isolation dist %.1f   L-ratio %.3f', q.isoDist, q.lRatio), ...
          sprintf('nearest-unit d'' %.1f (U%d)', q.nnDprime, q.nnUnit), ...
          sprintf('amp cutoff %.2f   presence %.2f', q.ampCutoff, q.presence)};
for k = 1:numel(lines_)
    text(0, 1 - (k - 1) * 0.085, lines_{k}, 'FontSize', 9, 'Units', 'normalized');
end
rl = wrap_text(q.reasons, 55);
for k = 1:numel(rl)
    text(0, 0.1 - (k - 1) * 0.07, rl{k}, 'FontSize', 8, 'Units', 'normalized', 'Color', [0.4 0.1 0.1]);
end

save_figure(fig, fileName, O);
end

function c = label_color(lab)
switch lab
    case 'single', c = [0.10 0.45 0.80];
    case 'multi',  c = [0.85 0.45 0.10];
    otherwise,     c = [0.50 0.50 0.50];
end
end

function s = wrap_text(s, n)
words = strsplit(s, ' ');
out = {}; cur = '';
for k = 1:numel(words)
    if numel(cur) + numel(words{k}) + 1 > n
        out{end+1} = cur; cur = words{k}; %#ok<AGROW>
    else
        if isempty(cur), cur = words{k}; else, cur = [cur ' ' words{k}]; end
    end
end
out{end+1} = cur;
s = out;                     % cell array = one line per cell (works in MATLAB and Octave)
end
