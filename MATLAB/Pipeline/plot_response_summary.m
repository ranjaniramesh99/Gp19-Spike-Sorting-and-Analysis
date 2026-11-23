function plot_response_summary(R, F, O, fileName, dsName, useLabels)
% PLOT_RESPONSE_SUMMARY  Step 7 summary of all units in one dataset:
% normalised tuning curves sorted by BF, BF vs depth, and distributions of
% latency, response magnitude, bandwidth and phase locking.
% useLabels: cell of labels to include (default {'single'}); responsive
% units only for the tuning-based panels.
if nargin < 6, useLabels = {'single'}; end
keep = ismember({R.label}, useLabels);
if ~any(keep)
    warning('No units with labels %s; using all units.', strjoin(useLabels, '/'));
    keep = true(size(R));
end
Rk = R(keep);
resp = [Rk.responsive];
Rr = Rk(resp);
fk = F.freqs / 1000;
multi = F.nL > 1;
fig = figure('Visible', 'off', 'Color', 'w', 'Position', [50 50 1500 800]);

% 1. Normalised tuning curves, sorted by BF
subplot(2, 4, [1 5]);
if ~isempty(Rr)
    M = zeros(numel(Rr), F.nF);
    for k = 1:numel(Rr)
        v = Rr(k).tune(1, :) - Rr(k).spontRate;
        M(k, :) = v / max(max(v), eps);
    end
    [~, o] = sort([Rr.bfIdx]);
    imagesc(1:F.nF, 1:numel(Rr), M(o, :), [-0.5 1]); colorbar;
    lab = arrayfun(@(r) sprintf('U%d', r.unit), Rr(o), 'UniformOutput', false);
    set(gca, 'YTick', 1:numel(Rr), 'YTickLabel', lab);
    xt = 1:max(1, round(F.nF / 6)):F.nF;
    set(gca, 'XTick', xt, 'XTickLabel', arrayfun(@(v) sprintf('%.1f', v), fk(xt), 'UniformOutput', false));
    xlabel('Tone frequency (kHz)');
end
title(sprintf('Normalised tuning (%d responsive of %d)', numel(Rr), numel(Rk)));

% 2. BF vs depth
subplot(2, 4, 2); hold on;
if ~isempty(Rr)
    plot([Rr.bfHz] / 1000, [Rr.y], 'o', 'MarkerFaceColor', [0.1 0.45 0.8], 'MarkerEdgeColor', 'none');
    set(gca, 'XScale', 'log'); xlim([fk(1) fk(end)]);
end
xlabel('BF (kHz)'); ylabel('depth y on probe (\mum)'); title('Best frequency vs position');

% 3-6. Distributions
dist_panel(subplot(2, 4, 3), [Rr.latencyMs], 'latency (ms)', 'Response latency');
dist_panel(subplot(2, 4, 4), [Rr.magnitude], 'driven - spont (spikes/s)', 'Response magnitude at BF');
dist_panel(subplot(2, 4, 6), [Rr.bw50Oct], 'BW50 (octaves)', 'Tuning bandwidth');
vsb = [Rk.vsBest];
ax = subplot(2, 4, 7);
dist_panel(ax, vsb(~isnan(vsb)), 'max significant vector strength', ...
    sprintf('Phase locking: %d of %d units', sum(~isnan(vsb)), numel(Rk)));

% 7. Threshold / CF, or spontaneous vs driven
subplot(2, 4, 8); hold on;
if multi && ~isempty(Rr)
    th = [Rr.thresholdDb];
    plot([Rr.cfHz] / 1000, th, 'o', 'MarkerFaceColor', [0.85 0.45 0.1], 'MarkerEdgeColor', 'none');
    set(gca, 'XScale', 'log'); xlabel('CF (kHz)'); ylabel('threshold (dB)');
    title('Threshold vs characteristic frequency');
else
    if ~isempty(Rk)
        plot([Rk.spontRate], [Rk.spontRate] + [Rk.magnitude], 'o', 'MarkerFaceColor', [0.5 0.5 0.5], 'MarkerEdgeColor', 'none');
        if ~isempty(Rr)
            plot([Rr.spontRate], [Rr.spontRate] + [Rr.magnitude], 'o', 'MarkerFaceColor', [0.1 0.45 0.8], 'MarkerEdgeColor', 'none');
        end
        mx = max([1, [Rk.spontRate] + max(0, [Rk.magnitude])]);
        plot([0 mx], [0 mx], 'k:');
    end
    xlabel('spontaneous (spikes/s)'); ylabel('driven at BF (spikes/s)');
    title('Driven vs spontaneous (blue = responsive)');
end
axes('Parent', fig, 'Position', [0 0.96 1 0.04], 'Visible', 'off');
text(0.5, 0.5, sprintf('%s: response properties of %s units', dsName, strjoin(useLabels, '/')), ...
     'HorizontalAlignment', 'center', 'FontWeight', 'bold');
save_figure(fig, fileName, O);
end

function dist_panel(ax, v, xl, ttl)
axes(ax); hold on;
v = v(~isnan(v));
if ~isempty(v)
    nb = max(5, min(20, round(sqrt(numel(v)) * 2)));
    lo = min(v); hi = max(v);
    if hi - lo < 1e-9 * max(1, abs(hi)), lo = lo - 0.5; hi = hi + 0.5; end
    e = linspace(lo, hi + 1e-9 * max(1, abs(hi)), nb + 1);
    c = accumarray(min(nb, floor((v(:) - e(1)) / (e(2) - e(1))) + 1), 1, [nb 1]);
    bar(e(1:end-1) + (e(2) - e(1)) / 2, c, 1, 'FaceColor', [0.6 0.7 0.85], 'EdgeColor', 'none');
    yl = ylim; plot([median(v) median(v)], yl, 'r-');
    title(sprintf('%s (median %.2g, n=%d)', ttl, median(v), numel(v)));
else
    title(sprintf('%s (none)', ttl));
end
xlabel(xl); ylabel('units');
end
