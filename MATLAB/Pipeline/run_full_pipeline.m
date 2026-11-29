%% run_full_pipeline.m
%   step 1    load, band-pass filter, common median reference, noise, detection
%   step 2    merge detections of the same spike across neighboring sites
%   step 3    PCA + position features, Gaussian mixture (BIC), split/unit merges
%   step 4    quality metrics, single/multi/noise labels, second sorter comparison
%   steps 6-7 trial alignment, rasters, PSTHs, tuning curves, BF, threshold/CF,
%             response magnitude, latency, bandwidth, phase locking
%   step 8    cross-correlograms, putative connections, noise correlations
%   then      comparison of the two datasets


clear; close all; clc;
here = fileparts(mfilename('fullpath'));
if isempty(here), here = pwd; end
addpath(here);
if exist('OCTAVE_VERSION', 'builtin'), pkg load statistics; pkg load signal; end
[DS, toolsDir] = project_paths(here);

DATASETS_TO_RUN = [1 2];       

P = sort_defaults();
P.band           = [250 6200];
P.detector       = 'amplitude';  
P.kThr           = 4.5;         
P.exampleChannel = [10];          

O = ana_defaults();
O.outDir = fullfile(here, 'pipeline_output');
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
