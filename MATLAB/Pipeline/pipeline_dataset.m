function A = pipeline_dataset(ds, P, O)
% PIPELINE_DATASET  The entire process for one dataset:
%   step 1    load, filter, common median reference, noise, detection
%   step 2    merge detections of the same spike across sites
%   step 3    PCA + position features, Gaussian mixture clustering, merges
%   step 4    quality metrics, single/multi/noise labels, second sorter
%   steps 6-7 trial table, rasters, PSTHs, tuning, threshold/CF, phase locking
%   step 8    cross-correlograms, connections, noise correlations
% ds: name, tag, dataDir, chanMapFile, stimFile, eventsFile.
% P : sorting settings (sort_defaults);  O : analysis settings (ana_defaults).
% Everything is saved in O.outDir/<tag>/.
tStart = tic;
out = fullfile(O.outDir, ds.tag);
if ~exist(out, 'dir'), mkdir(out); end
fprintf('\n################ %s ################\n', ds.name);

% The analysis must use the same merge window and refractory settings as the sorter
O.mergeUm = P.mergeUm; O.mergeMs = P.mergeMs;
O.censorMs = max(P.deadMs, P.mergeMs); O.refrMs = P.refrMs;

fprintf('\n--- Step 1: loading and filtering ---\n');
D = load_and_filter(ds.dataDir, ds.chanMapFile, P);
S = sort_spikes(D, P);


% Sorting results, in the same format as spike_sort_steps123.m (plus all
% events), so run_analysis.m can redo steps 4-8 alone later.
R = struct();
R.units = S.units; R.P = S.P; R.t = S.t; R.c = S.c;
R.FS = D.FS; R.t0 = D.t0; R.nS = D.nS;
R.siteTable = struct('site', (1:numel(D.xs))', 'probeIndex', D.sites(:), 'fileChannel', D.chans(:), ...
                     'x_um', D.xs(:), 'y_um', D.ys(:), 'noiseSigma_uV', D.sig(:));
save(fullfile(out, [ds.tag '_sorting_results.mat']), '-struct', 'R', '-v7');
clear R
N = plot_sorting_figures(D, S, O, fullfile(out, 'steps1-3'), ds.name);

Dd = struct();
Dd.name = ds.name; Dd.tag = ds.tag;
Dd.units = S.units;
Dd.X = D.X; Dd.sig = D.sig; Dd.xs = D.xs; Dd.ys = D.ys; Dd.FS = D.FS; Dd.t0 = D.t0;
Dd.S = load_stimulus(ds.stimFile);
Dd.ev = ds.eventsFile;
Dd.evAll = struct('t', S.t(:), 'c', S.c(:));
nClusters = S.nClusters;
clear D S
A = analyze_dataset(Dd, O);
clear Dd
A.sortingNumbers = N;
A.nClusters = nClusters;
A.sortSettings = P;
fprintf('\n%s finished in %.1f min. Output: %s\n', ds.name, toc(tStart) / 60, out);
end
