function N = plot_sorting_figures(D, S, O, outDir, dsName)
% PLOT_SORTING_FIGURES  Figures and numbers for steps 1-3 (saved as PNG in
% outDir). Returns N, the numbers quoted in the printout.
%   step1_spectrum.png       raw vs filtered vs filtered + common median reference
%   step1_detection.png      raw and filtered trace, threshold, detections
%   step1_cmr.png            what the common median reference removed
%   step1_noise_map.png      noise sigma of every site on the probe
%   step2_merge_example.png  one spike on nearby channels: kept vs merged detections
%   step2_spread_vs_snr.png  detections per spike vs spike size
%   step3_pca_site.png       PCA and position clusters of the busiest site
%   step3_unit_footprints.png, step3_isi.png   all units
if ~exist(outDir, 'dir'), mkdir(outDir); end
P = S.P; FS = D.FS; xs = D.xs(:); ys = D.ys(:); sig = D.sig(:);
ex = D.exSite; chEx = D.chans(ex);
exRaw = double(D.exRaw(:)'); nEx = numel(exRaw);
exFilt = double(D.X(ex, 1:nEx));
[b, a] = butter(P.filtOrder, P.band / (FS / 2), 'bandpass');
exNoCMR = filtfilt(b, a, exRaw);
tw = -P.pre:(P.post - 1);
N = struct();
N.exampleChannel = chEx;
N.sigmaNoCMR = median(abs(exNoCMR)) / 0.6745;
N.sigmaCMR = median(abs(exFilt)) / 0.6745;
N.nDetections = numel(S.tRaw); N.nEvents = numel(S.t);
N.detPerSecPerSite = numel(S.tRaw) / numel(sig) / (D.nS / FS);
N.detPerEvent = numel(S.tRaw) / max(1, numel(S.t));

% ---------- 1. Spectrum ----------
[pr, f] = welch_psd(exRaw - mean(exRaw), 8192, FS);
pn = welch_psd(exNoCMR, 8192, FS);
pf = welch_psd(exFilt, 8192, FS);
fig = figure('Visible', 'off', 'Color', 'w', 'Position', [50 50 800 520]);
k = f > 0;
loglog(f(k), pr(k), 'Color', [0.2 0.4 0.8]); hold on;
loglog(f(k), pn(k), 'Color', [0.95 0.6 0.1]);
loglog(f(k), pf(k), 'Color', [0.8 0.2 0.1]);
yl = ylim; plot([P.band(1) P.band(1)], yl, 'k--'); plot([P.band(2) P.band(2)], yl, 'k--');
xlabel('Frequency (Hz)'); ylabel('PSD (\muV^2/Hz)');
legend('raw', 'filtered', 'filtered + median reference', 'Location', 'southwest');
title(sprintf('%s, CH%d: power spectrum (band %g-%g Hz)', dsName, chEx, P.band(1), P.band(2)));
save_figure(fig, fullfile(outDir, 'step1_spectrum.png'), O);

% ---------- 2. Detection trace ----------
w0 = min(nEx - round(0.2 * FS), round(1 * FS)); w0 = max(w0, 1);
win = w0 + (0:min(nEx - w0, round(0.2 * FS)));
tt = (win - win(1)) / FS * 1000;
fig = figure('Visible', 'off', 'Color', 'w', 'Position', [50 50 1000 560]);
subplot(2, 1, 1); plot(tt, exRaw(win), 'k'); ylabel('\muV'); title(sprintf('CH%d raw', chEx));
subplot(2, 1, 2); plot(tt, exFilt(win), 'k'); hold on;
if strcmpi(P.detector, 'amplitude')
    plot([tt(1) tt(end)], -P.kThr * sig(ex) * [1 1], 'r--');
end
pk = S.tRaw(S.cRaw == ex & S.tRaw >= win(1) & S.tRaw <= win(end));
plot((pk - win(1)) / FS * 1000, exFilt(pk), 'rv', 'MarkerFaceColor', 'r');
xlabel('Time (ms)'); ylabel('\muV');
title(sprintf('Filtered %g-%g Hz%s; threshold -%.1f\\sigma, \\sigma = %.1f \\muV', P.band(1), P.band(2), ...
      ternary(P.useCMR, ' + median reference', ''), P.kThr, sig(ex)));
save_figure(fig, fullfile(outDir, 'step1_detection.png'), O);

% ---------- 3. Common median reference ----------
if P.useCMR
    fig = figure('Visible', 'off', 'Color', 'w', 'Position', [50 50 1000 650]);
    ax1 = subplot(3, 1, 1); plot(tt, exNoCMR(win), 'k'); ylabel('\muV');
    title(sprintf('CH%d filtered, no median reference (\\sigma = %.1f \\muV)', chEx, N.sigmaNoCMR));
    ax2 = subplot(3, 1, 2); plot(tt, exNoCMR(win) - exFilt(win), 'Color', [0 0.35 0.8]); ylabel('\muV');
    title('Median across all sites (removed)');
    ax3 = subplot(3, 1, 3); plot(tt, exFilt(win), 'k'); ylabel('\muV'); xlabel('Time (ms)');
    title(sprintf('Filtered + median reference (\\sigma = %.1f \\muV)', N.sigmaCMR));
    yl = [min([ylim(ax1) ylim(ax2) ylim(ax3)]) max([ylim(ax1) ylim(ax2) ylim(ax3)])];
    ylim(ax1, yl); ylim(ax2, yl); ylim(ax3, yl);
    save_figure(fig, fullfile(outDir, 'step1_cmr.png'), O);
end

% ---------- 4. Noise map ----------
fig = figure('Visible', 'off', 'Color', 'w', 'Position', [50 50 420 700]);
scatter(xs, ys, 140, sig, 'filled', 's'); axis equal; colorbar;
caxis([0 max(2 * median(sig), max(sig) * 1.01)]);
for k = 1:numel(xs), text(xs(k) + 4, ys(k), sprintf('%d', D.chans(k)), 'FontSize', 6); end
xlabel('x (\mum)'); ylabel('depth y (\mum)'); title('Noise \sigma per site (\muV), CH numbers');
save_figure(fig, fullfile(outDir, 'step1_noise_map.png'), O);

% Expected false detections from Gaussian noise alone (Rice's formula)
fRms = sqrt(sum(f.^2 .* pf) / sum(pf));
N.fRms = fRms; N.ks = [3 3.5 4 4.5 5]; N.falsePerSec = fRms * exp(-N.ks.^2 / 2);

% ---------- 5. Merge example ----------
halfW = round(1.5e-3 * FS);
[~, o] = sort(S.amp);
e = 0;
for r = max(1, round(0.02 * numel(o))):numel(o)
    if S.t(o(r)) - halfW >= 1 && S.t(o(r)) + halfW <= D.nS, e = o(r); break; end
end
if e > 0
    home = S.c(e); te = S.t(e);
    fig = figure('Visible', 'off', 'Color', 'w', 'Position', [50 50 1200 600]);
    subplot(1, 2, 1);
    E = zeros(size(D.X, 1), numel(tw));
    for r = 1:size(D.X, 1), E(r, :) = double(D.X(r, te + tw)); end
    footprint(E, xs, ys, home, 70, [0 0.3 0.8]);
    title('One spike across neighbouring sites');
    subplot(1, 2, 2); hold on;
    nbS = find(hypot(xs - xs(home), ys - ys(home)) <= P.mergeUm);
    [~, so] = sort(ys(nbS)); nbS = nbS(so);
    wv = te + (-halfW:halfW); tms = (wv - te) / FS * 1000;
    Xw = double(D.X(nbS, wv));
    gap = max(4 * max(sig(nbS)), 1.2 * max(-min(Xw, [], 2)));   % room for the largest spike
    for k = 1:numel(nbS)
        s = nbS(k); off = -k * gap;
        plot(tms, double(D.X(s, wv)) + off, 'k');
        text(tms(1), off, sprintf('CH%d ', D.chans(s)), 'HorizontalAlignment', 'right', 'FontSize', 8);
        dd = find(S.cRaw == s & S.tRaw >= wv(1) & S.tRaw <= wv(end));
        for j = dd'
            x = (S.tRaw(j) - te) / FS * 1000; y = double(D.X(s, S.tRaw(j))) + off;
            if S.keep(j)
                plot(x, y, 'rv', 'MarkerFaceColor', 'r', 'MarkerSize', 8);
            else
                plot(x, y, 'v', 'Color', [0.5 0.5 0.5], 'MarkerSize', 7);
            end
        end
    end
    yl = [-(numel(nbS) + 1) * gap, 0]; ylim(yl);
    plot(-P.mergeMs * [1 1], yl, 'b:'); plot(P.mergeMs * [1 1], yl, 'b:');
    set(gca, 'YTick', []); xlabel('Time from spike (ms)');
    title(sprintf('Channels within %g \\mum: kept (red) vs merged (grey)', P.mergeUm));
    save_figure(fig, fullfile(outDir, 'step2_merge_example.png'), O);
end

% ---------- 6. Detections per spike vs spike size ----------
Wm = round(P.mergeMs * FS / 1000);
Dm = hypot(xs - xs', ys - ys') <= P.mergeUm;
nDet = zeros(numel(S.t), 1); lo = 1;
for i = 1:numel(S.t)
    while S.tRaw(lo) <= S.t(i) - Wm, lo = lo + 1; end
    hi = lo;
    while hi < numel(S.tRaw) && S.tRaw(hi + 1) < S.t(i) + Wm, hi = hi + 1; end
    nDet(i) = sum(Dm(S.c(i), S.cRaw(lo:hi)));
end
snrEv = -S.amp ./ sig(S.c);
edges = [P.kThr 6 8 12 20 Inf];
if ~strcmpi(P.detector, 'amplitude'), edges = [0 4 6 8 12 20 Inf]; end
mDet = nan(1, numel(edges) - 1); nIn = zeros(1, numel(edges) - 1); labs = cell(1, numel(edges) - 1);
for k = 1:numel(edges) - 1
    in = snrEv >= edges(k) & snrEv < edges(k + 1);
    nIn(k) = sum(in); if nIn(k) > 0, mDet(k) = mean(nDet(in)); end
    if isinf(edges(k + 1)), labs{k} = sprintf('>%g', edges(k)); else, labs{k} = sprintf('%g-%g', edges(k), edges(k + 1)); end
end
N.snrBins = labs; N.detPerEventBySNR = mDet; N.eventsBySNR = nIn;
fig = figure('Visible', 'off', 'Color', 'w', 'Position', [50 50 700 450]);
bar(1:numel(mDet), mDet, 'FaceColor', [0.4 0.6 0.85]);
set(gca, 'XTick', 1:numel(mDet), 'XTickLabel', labs);
for k = 1:numel(mDet), text(k, mDet(k), sprintf('n=%d', nIn(k)), 'HorizontalAlignment', 'center', 'VerticalAlignment', 'bottom', 'FontSize', 8); end
xlabel('spike size on its home site (\times noise \sigma)'); ylabel('detections merged into one spike');
title(sprintf('Larger spikes reach more sites (overall %.2f per spike)', N.detPerEvent));
save_figure(fig, fullfile(outDir, 'step2_spread_vs_snr.png'), O);

% ---------- 7. PCA of the busiest site ----------
if ~isempty(S.siteInfo)
    [~, k] = max(arrayfun(@(s) size(s.score, 1), S.siteInfo));
    Si = S.siteInfo(k);
    fig = figure('Visible', 'off', 'Color', 'w', 'Position', [50 50 1200 520]);
    u0 = Si.label == 0;
    ks = setdiff(unique(Si.label), 0)';
    cols = lines(max(1, numel(ks)));
    subplot(1, 2, 1); hold on;
    plot(Si.score(u0, 1), Si.score(u0, 2), '.', 'Color', [0.75 0.75 0.75], 'MarkerSize', 4);
    for q = 1:numel(ks)
        m = Si.label == ks(q);
        plot(Si.score(m, 1), Si.score(m, 2), '.', 'Color', cols(q, :), 'MarkerSize', 5);
    end
    xlabel('PC1'); ylabel('PC2');
    title(sprintf('CH%d (busiest site): %d events, %d clusters, %d unsorted, %d splits merged', ...
          D.chans(Si.site), size(Si.score, 1), Si.nClust, Si.nUnsorted, Si.nMerged));
    if ~isempty(Si.pos)
        subplot(1, 2, 2); hold on;
        plot(Si.pos(u0, 1), Si.pos(u0, 2), '.', 'Color', [0.75 0.75 0.75], 'MarkerSize', 4);
        for q = 1:numel(ks)
            m = Si.label == ks(q);
            plot(Si.pos(m, 1), Si.pos(m, 2), '.', 'Color', cols(q, :), 'MarkerSize', 5);
        end
        axis equal; xlabel('estimated x (\mum)'); ylabel('estimated depth y (\mum)');
        title('Estimated spike positions (grey = unsorted)');
    end
    save_figure(fig, fullfile(outDir, 'step3_pca_site.png'), O);
end

% ---------- 8-9. Unit footprints and ISIs (pages of 25 units, ordered by depth) ----------
U = S.units; nAll = numel(U); perPage = 25;
nPages = ceil(nAll / perPage);
for pg = 1:nPages
    ids = (pg - 1) * perPage + 1:min(nAll, pg * perPage);
    nU = numel(ids);
    cols = lines(nU); nc = ceil(sqrt(nU)); nrw = ceil(nU / nc);
    if nPages > 1, sfx = sprintf('_%d', pg); else, sfx = ''; end
    fig = figure('Visible', 'off', 'Color', 'w', 'Position', [50 50 1300 1000]);
    for q = 1:nU
        u = ids(q);
        subplot(nrw, nc, q);
        footprint(U(u).tmpl, xs, ys, U(u).home, 50, cols(q, :));
        title(sprintf('U%d n=%d SNR %.1f', u, U(u).nSpikes, U(u).snr), 'FontSize', 8);
        xlabel(''); ylabel('');
    end
    save_figure(fig, fullfile(outDir, ['step3_unit_footprints' sfx '.png']), O);
    fig = figure('Visible', 'off', 'Color', 'w', 'Position', [50 50 1300 1000]);
    for q = 1:nU
        u = ids(q);
        subplot(nrw, nc, q);
        isi = diff(U(u).spikes) / FS * 1000; isi = isi(isi < 50);
        cnt = accumarray(min(50, floor(isi(:)) + 1), 1, [50 1]);
        bar(0.5:1:49.5, cnt, 1, 'FaceColor', cols(q, :), 'EdgeColor', 'none'); hold on;
        yl = ylim; plot(P.refrMs * [1 1], yl, 'r--');
        title(sprintf('U%d ISI<%.1fms: %.2f%%', u, P.refrMs, U(u).isiViolPct), 'FontSize', 8);
    end
    save_figure(fig, fullfile(outDir, ['step3_isi' sfx '.png']), O);
end

% ---------- Numbers for the report ----------
fprintf('\n===== Steps 1-3 numbers (%s) =====\n', dsName);
fprintf('Example channel CH%d: noise sigma %.1f uV without median reference, %.1f uV with it\n', chEx, N.sigmaNoCMR, N.sigmaCMR);
fprintf('Noise sigma across sites: median %.1f uV (range %.1f-%.1f)\n', median(sig), min(sig), max(sig));
fprintf('Detections: %d (%.2f per second per site)\n', N.nDetections, N.detPerSecPerSite);
fprintf('Expected crossings from Gaussian noise alone (f_rms = %.0f Hz), per second per site:\n', fRms);
for k = 1:numel(N.ks)
    fprintf('   %.1f sigma: %.3f%s\n', N.ks(k), N.falsePerSec(k), ternary(abs(N.ks(k) - P.kThr) < 1e-9, '   <- current threshold', ''));
end
fprintf('Merging: %d detections -> %d spikes (%.2f per spike)\n', N.nDetections, N.nEvents, N.detPerEvent);
fprintf('Detections per spike by size: ');
for k = 1:numel(labs), fprintf('%s sigma: %.2f (n=%d)  ', labs{k}, mDet(k), nIn(k)); end
fprintf('\nClustering: %d clusters -> %d units\n', S.nClusters, numel(S.units));
end

% ======================================================================
function [p, f] = welch_psd(x, nfft, fs)
x = x(:);
nfft = min(nfft, 2^floor(log2(numel(x))));
w = 0.5 - 0.5 * cos(2 * pi * (0:nfft-1)' / (nfft - 1));
step = nfft / 2;
nSeg = floor((numel(x) - nfft) / step) + 1;
acc = zeros(nfft, 1);
for s = 1:nSeg
    seg = x((s - 1) * step + (1:nfft)) .* w;
    acc = acc + abs(fft(seg)).^2;
end
p = acc / (nSeg * fs * sum(w.^2));
p = p(1:nfft/2 + 1); p(2:end-1) = 2 * p(2:end-1);
f = (0:nfft/2)' * fs / nfft;
end

function footprint(T, xs, ys, center, radius, col)
sel = find(hypot(xs - xs(center), ys - ys(center)) <= radius);
sc = 15 / max(abs(T(:)) + eps);
hx = linspace(-8, 8, size(T, 2));
hold on;
for s = sel'
    plot(xs(s) + hx, ys(s) + T(s, :) * sc, 'Color', col, 'LineWidth', 1);
end
plot(xs(sel), ys(sel), '.', 'Color', [0.7 0.7 0.7]);
axis equal; xlabel('x (\mum)'); ylabel('depth y (\mum)');
end

function s = ternary(c, a, b)
if c, s = a; else, s = b; end
end
