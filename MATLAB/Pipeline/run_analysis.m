%% run_analysis.m
% Redo ONLY steps 4, 6-7 and 8 (and the comparison) from saved sorting
% results, e.g. after changing quality criteria. For the entire process use
% run_full_pipeline.m. Run test_analysis_synthetic.m once first.
%
% INPUT for each dataset: the .mat file your sorter saved, containing
%   units  struct array, one element per sorted unit, with either
%          .spikes         sample numbers into the filtered data, or
%          .spikeTimesSec  spike times in s on the Open Ephys clock
%   P      filter settings used for sorting (P.band, P.filtOrder, P.useCMR)
%   t, c   (optional) all detected events from step 2: sample number and
%          home site. With them, isolation distance also counts unsorted
%          events as neighbours. In spike_sort_steps123.m, change the save
%          line to:  save(outFile, 'units', 'P', 'siteTable', 'TR', 'FS', 't0', 'nS', 't', 'c', '-v7.3');
%
% OUTPUT in O.outDir: one folder per dataset with figures (step4_*, step7_*,
% step8_*, units/unitNN_quality.png, units/unitNN_responses.png) and CSV
% tables (quality, responses, pairs), a results .mat per dataset, and
% dataset_comparison.png.

clear; close all; clc;
here = fileparts(mfilename('fullpath'));
if isempty(here), here = pwd; end
addpath(here);

%% ======================= SETTINGS (edit these) =======================
toolsDir = 'C:\Users\YOU\Desktop\Neuro_26_Proj\analysis-tools\NeuroData';   % load_open_ephys_data.m

DS(1).name        = 'Dataset 1';
DS(1).tag         = 'ds1';
DS(1).dataDir     = 'C:\Users\YOU\Desktop\Neuro_26_Proj\Dataset1';
DS(1).chanMapFile = fullfile(DS(1).dataDir, 'chanMap.mat');            % .mat or .m
DS(1).stimFile    = fullfile(DS(1).dataDir, 'stimulus.m');
DS(1).eventsFile  = fullfile(DS(1).dataDir, 'all_channels.events');
DS(1).sortFile    = fullfile(here, 'pipeline_output', 'ds1', 'ds1_sorting_results.mat');   % saved by run_full_pipeline.m

DS(2).name        = 'Dataset 2';
DS(2).tag         = 'ds2';
DS(2).dataDir     = 'C:\Users\YOU\Desktop\Neuro_26_Proj\Dataset2';
DS(2).chanMapFile = fullfile(DS(2).dataDir, 'chanMap.mat');
DS(2).stimFile    = fullfile(DS(2).dataDir, 'stimulus.m');
DS(2).eventsFile  = fullfile(DS(2).dataDir, 'all_channels.events');
DS(2).sortFile    = fullfile(here, 'pipeline_output', 'ds2', 'ds2_sorting_results.mat');

O = ana_defaults();                 % every setting is explained in ana_defaults.m
O.outDir = fullfile(here, 'analysis_output');
% Examples of settings you may want to change:
% O.addStimDelay = true;            % if the trial table printout says the TTL marks trial start
% O.minSNR = 5;                     % stricter single-unit criteria
% O.includeLabels = {'single', 'multi'};   % include multi-units in the cross-correlograms

%% ======================= RUN =======================
addpath(toolsDir);
if ~exist(O.outDir, 'dir'), mkdir(O.outDir); end
A = cell(1, numel(DS));
for d = 1:numel(DS)
    fprintf('\n######## %s ########\n', DS(d).name);
    R = load(DS(d).sortFile);
    if ~isfield(R, 'P'), R.P = struct(); warning('No P in %s: assuming 300-6000 Hz, order 3, CMR on.', DS(d).sortFile); end
    F = load_and_filter(DS(d).dataDir, DS(d).chanMapFile, R.P);
    if isfield(R, 'nS') && R.nS ~= F.nS
        warning('Sample count differs from the sorting run (%d vs %d): spikes may not line up.', R.nS, F.nS);
    end
    Dd = struct();
    Dd.name = DS(d).name; Dd.tag = DS(d).tag;
    Dd.units = R.units;
    Dd.X = F.X; Dd.sig = F.sig; Dd.xs = F.xs; Dd.ys = F.ys; Dd.FS = F.FS; Dd.t0 = F.t0;
    Dd.S = load_stimulus(DS(d).stimFile);
    Dd.ev = DS(d).eventsFile;
    Dd.evAll = [];
    if isfield(R, 't') && isfield(R, 'c'), Dd.evAll = struct('t', R.t(:), 'c', R.c(:)); end
    clear F R
    A{d} = analyze_dataset(Dd, O);
    clear Dd
    result = A{d}; %#ok<NASGU>
    save(fullfile(O.outDir, [DS(d).tag '_analysis_results.mat']), 'result', '-v7');
end

%% ======================= COMPARE DATASETS =======================
if numel(A) == 2
    T = compare_datasets({A{1}.R, A{2}.R}, {A{1}.units, A{2}.units}, {A{1}.P, A{2}.P}, ...
                         {DS.name}, O, fullfile(O.outDir, 'dataset_comparison.png'), {'single'});
end
fprintf('\nDone. Everything is in %s\n', O.outDir);
