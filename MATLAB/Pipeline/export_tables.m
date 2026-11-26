function export_tables(units, R, P, outDir, dsTag)
% EXPORT_TABLES  Write CSV tables of quality metrics, response properties
% and pairwise correlations (open in Excel, or paste into the report).
if ~isempty(units) && isfield(units, 'quality')
    h = {'unit', 'label', 'nSpikes', 'rateHz', 'peakSite', 'x_um', 'y_um', 'ampUv', 'snr', 'ampCV', ...
         'wfCorr', 'decayRho', 'spreadUm', 'isiViolPct', 'contamination', 'ampCutoff', 'presence', ...
         'isoDist', 'lRatio', 'nnDprime', 'agreement2ndSorter', 'reasons'};
    rows = cell(numel(units), numel(h));
    for u = 1:numel(units)
        q = units(u).quality;
        ag = NaN; if isfield(units, 'agreement'), ag = units(u).agreement; end
        rows(u, :) = {u, q.label, q.nSpikes, q.rateHz, q.peakSite, q.x, q.y, q.ampUv, q.snr, q.ampCV, ...
                      q.wfCorr, q.decayRho, q.spreadUm, q.isiViolPct, q.fpHill, q.ampCutoff, q.presence, ...
                      q.isoDist, q.lRatio, q.nnDprime, ag, q.reasons};
    end
    write_csv(fullfile(outDir, [dsTag '_quality.csv']), h, rows);
end
if ~isempty(R)
    h = {'unit', 'label', 'responsive', 'tuned', 'spontHz', 'bfHz', 'magnitudeHz', 'spikesPerTone', ...
         'latencyMs', 'firstSpikeMs', 'bw50Oct', 'bwSigOct', 'thresholdDb', 'thresholdAttnDb', 'cfHz', 'vsAtBF', ...
         'vsBestSig', 'maxPhaseLockedHz', 'pBF', 'pTuned'};
    rows = cell(numel(R), numel(h));
    for k = 1:numel(R)
        r = R(k);
        rows(k, :) = {r.unit, r.label, double(r.responsive), double(r.tuned), r.spontRate, r.bfHz, ...
                      r.magnitude, r.spikesPerTone, r.latencyMs, r.fslMs, r.bw50Oct, r.bwSigOct, ...
                      r.thresholdDb, r.thresholdAttnDb, r.cfHz, r.vsAtBF, r.vsBest, r.fMaxLockHz, r.pBF, r.pTuned};
    end
    write_csv(fullfile(outDir, [dsTag '_responses.csv']), h, rows);
end
if ~isempty(P)
    h = {'unitA', 'unitB', 'distanceUm', 'class', 'peakLagMs', 'excessSpikes', 'efficacy', ...
         'broadExcessZ', 'noiseCorr_rsc', 'p_rsc', 'rscSignificantBonferroni'};
    rows = cell(numel(P), numel(h));
    for k = 1:numel(P)
        p = P(k);
        rows(k, :) = {p.ui, p.uj, p.dist, p.class, p.peakLagMs, p.peakExcess, p.efficacy, ...
                      p.broadZ, p.rsc, p.prsc, double(p.rscSig)};
    end
    write_csv(fullfile(outDir, [dsTag '_pairs.csv']), h, rows);
end
end
