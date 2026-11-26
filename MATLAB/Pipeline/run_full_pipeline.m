%% run_full_pipeline.m
% THE ENTIRE PROJECT, for both datasets, in one run:
%   step 1    load, band-pass filter, common median reference, noise, detection
%   step 2    merge detections of the same spike across neighbouring sites
%   step 3    PCA + position features, Gaussian mixture (BIC), split/unit merges
%   step 4    quality metrics, single/multi/noise labels, second sorter comparison
%   steps 6-7 trial alignment, rasters, PSTHs, tuning curves, BF, threshold/CF,
%             response magnitude, latency, bandwidth, phase locking
%   step 8    cross-correlograms, putative connections, noise correlations
%   then      comparison of the two datasets
%
% HOW TO USE
%   1. Run test_full_pipeline_synthetic.m once (fake data, known answers).
%   2. Fill in the SETTINGS below: paths, and the sorting settings you chose.
%   3. Run this script. Each dataset takes several minutes (loading 62
%      channels is the slow part). Everything is written to O.outDir:
%        pipeline_log.txt               all printed numbers (quote these)
%        dsN/steps1-3/*.png             filtering, detection, merging, clustering
%        dsN/step4_*.png, step7_*.png, step8_*.png, dsN/units/*.png
%        dsN/*.csv                      quality, responses, pairs
%        dsN/dsN_sorting_results.mat    sorted units (for run_analysis.m)
%        dsN_pipeline_results.mat       everything computed
%        dataset_comparison.png         the two datasets side by side
%   To redo only steps 4-8 later (e.g. new quality criteria), use
%   run_analysis.m with the saved dsN_sorting_results.mat files.
%
% Requires MATLAB R2016b+, Signal Processing Toolbox, Statistics and Machine
% Learning Toolbox, and load_open_ephys_data.m.

clear; close all; clc;
here = fileparts(mfilename('fullpath'));
if isempty(here), here = pwd; end
addpath(here);
if exist('OCTAVE_VERSION', 'builtin'), pkg load statistics; pkg load signal; end


%% ======================= SETTINGS (edit these) =======================
[DS, toolsDir] = project_paths(here);

DATASETS_TO_RUN = [1];       % e.g. 1 to run only dataset 1 (dataset 2 is then
                               % loaded from its saved results for the comparison)

% ---- Sorting (steps 1-3): every setting is explained in sort_defaults.m ----
P = sort_defaults();
P.band           = [250 6200];   % your chosen band (Hz)
P.detector       = 'amplitude';  % 'amplitude' or 'neo'
P.kThr           = 4.5;          % threshold in noise sigma (3.5 lets in many noise crossings)
P.exampleChannel = [10];           % CH number for the step 1 figures, [] = middle site
% P.useCMR = true;  P.mergeUm = 50;  P.maxK = 5;  P.unimodalRatio = 0.75;  ...

% ---- Analysis (steps 4, 6-8): every setting is explained in ana_defaults.m ----
O = ana_defaults();
O.outDir = fullfile(here, 'pipeline_output');
% O.addStimDelay = true;       % if the trial-table printout says the TTL marks trial start
% O.minSNR = 4;  O.maxFp = 0.1;  O.minIsoDist = 20;   % single-unit criteria
% O.includeLabels = {'single'};                      % units used in cross-correlograms

%% ======================= RUN =======================
if ~exist('load_open_ephys_data', 'file'), addpath(toolsDir); end
if ~exist('load_open_ephys_data', 'file')
    error('load_open_ephys_data.m not found: check toolsDir.');
end
for d=DATASETS_TO_RUN
    assert(isfolder(DS(d).dataDir),'Missing data folder: %s',DS(d).dataDir);
    for f={DS(d).chanMapFile,DS(d).stimFile,DS(d).eventsFile}
        assert(isfile(f{1}),'Missing input: %s',f{1});
    end
end
if ~exist(O.outDir, 'dir'), mkdir(O.outDir); end
diary(fullfile(O.outDir, 'pipeline_log.txt'));
logCleanup = onCleanup(@() diary('off'));
fprintf('Pipeline started %s\n', datestr(now));
tAll = tic;
A = cell(1, numel(DS));
for d = DATASETS_TO_RUN
    A{d} = pipeline_dataset(DS(d), P, O);
    result = A{d}; %#ok<NASGU>
    save(fullfile(O.outDir, [DS(d).tag '_pipeline_results.mat']), 'result', '-v7');
    clear result
end

%% ======================= COMPARE DATASETS =======================
for d = 1:numel(DS)
    f = fullfile(O.outDir, [DS(d).tag '_pipeline_results.mat']);
    if isempty(A{d}) && exist(f, 'file')
        L = load(f); A{d} = L.result; clear L
        fprintf('Loaded saved results for %s\n', DS(d).name);
    end
end
if numel(A) == 2 && ~isempty(A{1}) && ~isempty(A{2})
    compare_datasets({A{1}.R, A{2}.R}, {A{1}.units, A{2}.units}, {A{1}.P, A{2}.P}, ...
                     {DS.name}, O, fullfile(O.outDir, 'dataset_comparison.png'), {'single'});
end
fprintf('\nAll done in %.1f min. Everything is in %s\n', toc(tAll) / 60, O.outDir);
diary off
