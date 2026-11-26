function plot_unit_responses(r, F, O, fileName, dsName)
% PLOT_UNIT_RESPONSES  Raster (sorted by level and frequency), PSTH, tuning
% curve (and frequency-response area if several levels), phase locking.
if nargin < 5, dsName = ''; end
multi = F.nL > 1;
fig = figure('Visible', 'off', 'Color', 'w', 'Position', [50 50 1400 750]);
if multi, nc = 3; else, nc = 2; end
fk = F.freqs / 1000;

% ---------- Raster ----------
subplot(2, nc, 1); hold on;
ord = sortrows([F.li(:), F.fi(:), (1:F.nTr)'], [-1 2 3]);   % quietest level at bottom
tr = ord(:, 3);
xx = []; yy = [];
for row = 1:numel(tr)
    x = r.rel{tr(row)}(:)';
    xx = [xx, [x; x; nan(size(x))]]; %#ok<AGROW>
    yy = [yy, [row - 0.4 + 0 * x; row + 0.4 + 0 * x; nan(size(x))]]; %#ok<AGROW>
end
fill([0 F.durMed F.durMed 0], [0.5 0.5 numel(tr) + 0.5 numel(tr) + 0.5], [1 0.93 0.8], 'EdgeColor', 'none');
if ~isempty(xx), plot(xx(:), yy(:), 'k', 'LineWidth', 0.5); end
% y ticks: one label every few frequencies
fiSorted = F.fi(tr); liSorted = F.li(tr);
tickRows = []; tickLab = {};
stepT = max(1, round(F.nF * F.nL / 10));
for l = F.nL:-1:1
    if multi
        rowsL = find(liSorted == l);
        text(F.durMed + O.rasterPostMs, mean(rowsL), [' ' level_label(F, l)], 'FontSize', 8, 'Color', [0 0 0.7]);
    end
    for f = 1:stepT:F.nF
        rows = find(liSorted == l & fiSorted == f);
        if ~isempty(rows)
            tickRows(end+1) = mean(rows); %#ok<AGROW>
            tickLab{end+1} = sprintf('%.1f', fk(f)); %#ok<AGROW>
        end
    end
    if multi && l > 1
        b = find(liSorted == l, 1, 'last');
        plot([-O.rasterPreMs F.durMed + O.rasterPostMs], [b b] + 0.5, 'b-');
    end
end
[tickRows, o] = sort(tickRows);
set(gca, 'YTick', tickRows, 'YTickLabel', tickLab(o));
xlim([-O.rasterPreMs F.durMed + O.rasterPostMs]); ylim([0.5 numel(tr) + 0.5]);
xlabel('Time from tone onset (ms)'); ylabel('Tone frequency (kHz)');
if multi
    title('Raster (blocks = levels, loudest on top)');
else
    title('Raster sorted by frequency');
end

% ---------- PSTH ----------
subplot(2, nc, 2); hold on;
yl = max([r.psthAll r.psthBF 1]) * 1.1;
fill([r.win(1) r.win(2) r.win(2) r.win(1)], [0 0 yl yl], [0.9 0.95 1], 'EdgeColor', 'none');
plot([0 0], [0 yl], 'k:'); plot([F.durMed F.durMed], [0 yl], 'k:');
h1 = plot(r.psthT, r.psthAll, 'Color', [0.5 0.5 0.5], 'LineWidth', 1.2);
h2 = plot(r.psthT, r.psthBF, 'Color', [0.8 0.2 0.1], 'LineWidth', 1.5);
plot([r.psthT(1) r.psthT(end)], [r.spontRate r.spontRate], 'b--');
ylim([0 yl]); xlim([r.psthT(1) r.psthT(end)]);
xlabel('Time from tone onset (ms)'); ylabel('spikes/s');
legend([h1 h2], {'all frequencies', 'BF \pm 1'}, 'Location', 'northeast');
title(sprintf('PSTH (%g-ms bins); latency %.1f ms; window shaded', O.psthBinMs, r.latencyMs));

% ---------- Tuning curve at the loudest level ----------
subplot(2, nc, nc + 1); hold on;
m = r.tune(1, :); e = r.tuneSem(1, :);
hE = errorbar(fk, m, e, 'k-'); set(hE, 'LineWidth', 1);
sg = r.tuneP(1, :) < O.alphaResp/F.nF & r.tuneNet(1,:) > 0;
plot(fk(sg), m(sg), 'o', 'MarkerFaceColor', [0.8 0.2 0.1], 'MarkerEdgeColor', 'none');
plot([fk(1) fk(end)], [r.spontRate r.spontRate], 'b--');
plot(r.bfHz / 1000, m(r.bfIdx), 'v', 'MarkerSize', 10, 'MarkerFaceColor', [0.1 0.6 0.2], 'MarkerEdgeColor', 'none');
set(gca, 'XScale', 'log'); xlim([fk(1)*0.95 fk(end)*1.05]);
xlabel('Tone frequency (kHz)'); ylabel('driven rate (spikes/s)');
if multi, lv = [' at ' level_label(F, 1)]; else, lv = ''; end
title(sprintf('Tuning%s: BF %.2f kHz, BW50 %.2f oct', lv, r.bfHz / 1000, r.bw50Oct));

% ---------- Frequency-response area (several levels) ----------
if multi
    subplot(2, nc, 3);
    A = r.tuneNet;
    imagesc(1:F.nF, 1:F.nL, A); colorbar; axis xy;
    set(gca, 'YDir', 'reverse');            % row 1 (loudest) at top
    yl_ = cell(F.nL, 1); for l = 1:F.nL, yl_{l} = level_label(F, l); end
    set(gca, 'YTick', 1:F.nL, 'YTickLabel', yl_);
    xt = 1:max(1, round(F.nF / 6)):F.nF;
    set(gca, 'XTick', xt, 'XTickLabel', arrayfun(@(v) sprintf('%.1f', v), fk(xt), 'UniformOutput', false));
    xlabel('Tone frequency (kHz)');
    title(sprintf('Response area (driven - spont); threshold %s dB, CF %.2f kHz', num2str(r.thresholdDb), r.cfHz / 1000));
end

% ---------- Phase locking ----------
subplot(2, nc, nc + 2); hold on;
plot(fk, r.vs, 'k.-');
plot(fk(r.vsSig), r.vs(r.vsSig), 'o', 'MarkerFaceColor', [0.8 0.2 0.1], 'MarkerEdgeColor', 'none');
plot([O.vsMaxHz O.vsMaxHz] / 1000, [0 1], 'r:');
set(gca, 'XScale', 'log'); xlim([fk(1)*0.95 fk(end)*1.05]); ylim([0 1]);
xlabel('Tone frequency (kHz)'); ylabel('vector strength');
title(sprintf('Phase locking: %d significant freq. (Rayleigh p<0.001)', sum(r.vsSig)));

% ---------- Text ----------
if multi
    subplot(2, nc, 2 * nc); axis off;
    txt = {sprintf('%s  Unit %d (%s)', dsName, r.unit, r.label), ...
           sprintf('spont %.1f spikes/s', r.spontRate), ...
           sprintf('BF %.2f kHz, response %.1f spikes/s', r.bfHz / 1000, r.magnitude), ...
           sprintf('threshold %s dB, CF %.2f kHz', num2str(r.thresholdDb), r.cfHz / 1000), ...
           sprintf('latency %.1f ms (first spike %.1f ms)', r.latencyMs, r.fslMs), ...
           sprintf('responsive: %d   tuned (ANOVA p=%.3g): %d', r.responsive, r.pTuned, r.tuned)};
    for k = 1:numel(txt), text(0, 1 - 0.12 * k, txt{k}, 'Units', 'normalized', 'FontSize', 10); end
end
annotation_title(fig, sprintf('%s  Unit %d (%s): BF %.2f kHz, response %.1f sp/s, latency %.1f ms, %s', ...
    dsName, r.unit, r.label, r.bfHz / 1000, r.magnitude, r.latencyMs, ...
    ternary(r.responsive, 'responsive', 'not responsive')));
save_figure(fig, fileName, O);
end

function s = level_label(F, l)
if ~isnan(F.levDb(l)), s = sprintf('%.0f dB SPL', F.levDb(l)); else, s = sprintf('%g dB attn', F.levKeys(l)); end
end

function annotation_title(fig, s)
axes('Parent', fig, 'Position', [0 0.96 1 0.04], 'Visible', 'off');
text(0.5, 0.5, s, 'HorizontalAlignment', 'center', 'FontWeight', 'bold', 'FontSize', 11);
end

function s = ternary(c, a, b)
if c, s = a; else, s = b; end
end
