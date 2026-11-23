function plot_crosscorr(P, units, selU, O, filePrefix, dsName)
% PLOT_CROSSCORR  Step 8 figures:
%   <prefix>_grid.png     CCGs of all pairs (up to 10 units) or the most
%                         notable pairs, with the expected baseline and the
%                         significance limit; significant bins in red
%   <prefix>_shift.png    raw trial CCG vs shift predictor for the pairs
%                         with the strongest correlation beyond the stimulus
%   <prefix>_summary.png  connection matrix, noise correlation vs distance
if isempty(P), return; end
n = numel(selU);
if n <= 10
    pairs = 1:numel(P); grid = true;
else
    score = arrayfun(@(p) min([p.pHi(p.test), 1]), P);
    [~, o] = sort(score);
    pairs = o(1:min(20, numel(o))); grid = false;
end

% ---------- CCG grid ----------
fig = figure('Visible', 'off', 'Color', 'w', 'Position', [30 30 1600 1100]);
for k = 1:numel(pairs)
    p = P(pairs(k));
    if grid
        subplot(n, n, (p.i - 1) * n + p.j);
    else
        subplot(4, 5, k);
    end
    hold on;
    v = abs(p.lagMs) <= 25;
    bar(p.lagMs(v), p.cnt(v), 1, 'FaceColor', [0.55 0.55 0.55], 'EdgeColor', 'none');
    s = v & (p.sigHi | p.sigLo);
    if any(s), bar(p.lagMs(s), p.cnt(s), 1, 'FaceColor', [0.85 0.15 0.1], 'EdgeColor', 'none'); end
    plot(p.lagMs(v), p.lam(v), 'b-', 'LineWidth', 1);
    plot(p.lagMs(v), poissinv(1 - p.alphaB, p.lam(v)), 'b:');
    xlim([-25 25]);
    title(sprintf('U%d-U%d %s', p.ui, p.uj, short_class(p.class)), 'FontSize', 7);
    set(gca, 'FontSize', 6);
end
if grid
    for k = 1:n
        subplot(n, n, (k - 1) * n + k); axis off;
        text(0.5, 0.5, sprintf('U%d', selU(k)), 'HorizontalAlignment', 'center', 'FontWeight', 'bold');
    end
end
axes('Parent', fig, 'Position', [0 0.965 1 0.03], 'Visible', 'off');
text(0.5, 0.5, sprintf('%s: cross-correlograms (lag = B relative to A, %.1f-ms bins; blue = expected, dotted = significance limit)', ...
     dsName, O.ccgBinMs), 'HorizontalAlignment', 'center', 'FontWeight', 'bold');
save_figure(fig, [filePrefix '_grid.png'], O);

% ---------- Shift predictor examples ----------
haveShift = ~isempty(P(1).raw);
if haveShift
    [~, o] = sort([P.broadZ], 'descend');
    o = o(1:min(6, numel(o)));
    fig = figure('Visible', 'off', 'Color', 'w', 'Position', [30 30 1400 600]);
    for k = 1:numel(o)
        p = P(o(k));
        subplot(2, 3, k); hold on;
        plot(p.shiftLagMs, p.raw, 'k-');
        plot(p.shiftLagMs, p.shift, 'r-');
        xlabel('lag (ms)'); ylabel('pairs');
        title(sprintf('U%d-U%d: z = %.1f, r_{sc} = %.2f', p.ui, p.uj, p.broadZ, p.rsc), 'FontSize', 9);
        if k == 1, legend('raw (same trial)', 'shift predictor', 'Location', 'best'); end
    end
    save_figure(fig, [filePrefix '_shift.png'], O);
end

% ---------- Summary ----------
fig = figure('Visible', 'off', 'Color', 'w', 'Position', [30 30 1400 450]);
subplot(1, 3, 1);
M = zeros(n);
for k = 1:numel(P)
    p = P(k);
    v = 0;
    if strncmp(p.class, 'excitatory', 10), v = 3;
    elseif strncmp(p.class, 'inhibitory', 10), v = -2;
    elseif strcmp(p.class, 'synchrony'), v = 2;
    elseif ~strcmp(p.class, 'none'), v = 1; end
    M(p.i, p.j) = v; M(p.j, p.i) = v;
end
imagesc(M, [-3 3]); colormap(gca, [linspace(0.2, 1, 32)', linspace(0.3, 1, 32)', ones(32, 1); ...
                                   ones(32, 1), linspace(1, 0.3, 32)', linspace(1, 0.2, 32)']);
lab = arrayfun(@(u) sprintf('U%d', u), selU, 'UniformOutput', false);
set(gca, 'XTick', 1:n, 'XTickLabel', lab, 'YTick', 1:n, 'YTickLabel', lab);
title('Fast correlations (red = excitatory/synchrony, blue = inhibitory)', 'FontSize', 9);

subplot(1, 3, 2); hold on;
d = [P.dist]; r = [P.rsc];
plot(d, r, 'o', 'MarkerEdgeColor', [0.4 0.4 0.4]);
sg = [P.rscSig];
plot(d(sg), r(sg), 'o', 'MarkerFaceColor', [0.85 0.15 0.1], 'MarkerEdgeColor', 'none');
plot(xlim, [0 0], 'k:');
xlabel('distance between units (\mum)'); ylabel('noise correlation r_{sc}');
title('Noise correlation vs distance (red: significant, Bonferroni)', 'FontSize', 9);

subplot(1, 3, 3); hold on;
z = [P.broadZ];
plot(d, z, 'o', 'MarkerEdgeColor', [0.4 0.4 0.4]);
plot(xlim, [O.broadZ O.broadZ], 'r:');
xlabel('distance between units (\mum)'); ylabel('excess over shift predictor (z)');
title('Correlation beyond shared stimulus drive', 'FontSize', 9);
save_figure(fig, [filePrefix '_summary.png'], O);
end

function s = short_class(c)
if strcmp(c, 'none'), s = ''; return; end
s = strrep(c, 'excitatory', 'exc');
s = strrep(s, 'inhibitory', 'inh');
s = strrep(s, 'possible duplicate unit', 'DUPLICATE?');
end
