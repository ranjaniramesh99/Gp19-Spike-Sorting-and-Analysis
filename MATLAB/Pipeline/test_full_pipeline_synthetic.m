%% test_full_pipeline_synthetic.m
% Tests the ENTIRE pipeline (steps 1-8 and the comparison) on two synthetic
% recordings written in the real Open Ephys file formats, with planted
% neurons whose answers are known. No real data is used. Takes a few minutes.
%   Dataset 1: 21 tones at one level. Neuron 3 phase-locks to tones up to
%              2.5 kHz and drives neuron 4 (2 ms lag). Neuron 5 is too small
%              to detect.
%   Dataset 2: 11 tones x 3 levels with known thresholds; channel map as .m;
%              the first TTL pulse is missing (tests the trial alignment).
% Checks: the sorter finds each planted neuron (recall and precision of its
% spike train >= 0.8), step 4 calls it single, and BF / threshold /
% connection come out right.

clear; close all;
if exist('OCTAVE_VERSION', 'builtin'), pkg load statistics; pkg load signal; end
warning('off', 'stats:gmdistribution:FailedToConverge');
warning('off', 'stats:gmdistribution:FailedToConvergeReps');
here = fileparts(mfilename('fullpath'));
if isempty(here), here = pwd; end
addpath(here);

%% ---- SETTING: folder that contains load_open_ephys_data.m ----
toolsDir = 'C:\Users\abkhd\Desktop\Neuro_26_Proj\analysis-tools\NeuroData';
if ~exist('load_open_ephys_data', 'file'), addpath(toolsDir); end
if ~exist('load_open_ephys_data', 'file'), error('load_open_ephys_data.m not found: set toolsDir.'); end

root = fullfile(tempdir, 'pipeline_synthetic_test');
if exist(root, 'dir'), rmdir(root, 's'); end
mkdir(root);
nrn = @(x, y, amp, width, bf, bw, spont, peak, lat, thr, lock, postOf, prob, lag) struct( ...
    'x', x, 'y', y, 'z', 20, 'amp', amp, 'width', width, 'bf', bf, 'bwOct', bw, 'spont', spont, ...
    'peak', peak, 'latMs', lat, 'thrDb', thr, 'lockMaxHz', lock, 'postOf', postOf, ...
    'postProb', prob, 'postLagMs', lag);

cfg = struct('seed', 11, 'freqs', 1000 * 2.^(0:0.25:5), 'attn', 0, 'reps', 8, 'durMs', 100, ...
             'itiS', 0.5, 'noiseSd', 8, 'contaminate', 0, 'noiseUnit', false, 'dropFirstTTL', false);
cfg.neurons = [nrn(30, 30, 150, 0.15, 4000, 0.5, 3, 80, 15, 0, 0, 0, 0, 0), ...
               nrn(70, 60, 120, 0.25, 12000, 0.6, 5, 60, 20, 0, 0, 0, 0, 0), ...
               nrn(40, 95, 110, 0.18, 1500, 0.6, 4, 70, 18, 0, 2500, 0, 0, 0), ...
               nrn(20, 110, 100, 0.22, 8000, 0.5, 4, 50, 22, 0, 0, 3, 0.3, 2), ...
               nrn(80, 20, 25, 0.20, 6000, 0.6, 8, 30, 25, 0, 0, 0, 0, 0)];
T1 = make_fake_openephys(fullfile(root, 'Dataset1'), cfg, false);

cfg = struct('seed', 12, 'freqs', 1000 * 2.^(0:0.5:5), 'attn', [0 20 40], 'reps', 6, 'durMs', 100, ...
             'itiS', 0.5, 'noiseSd', 8, 'contaminate', 0, 'noiseUnit', false, 'dropFirstTTL', true);
cfg.neurons = [nrn(30, 40, 140, 0.15, 6000, 0.6, 3, 80, 16, 60, 0, 0, 0, 0), ...
               nrn(70, 90, 120, 0.22, 3000, 0.6, 4, 70, 20, 40, 0, 0, 0, 0), ...
               nrn(40, 20, 110, 0.20, 3000, 0.6, 6, 0, 20, 0, 0, 0, 0, 0), ...
               nrn(60, 110, 100, 0.25, 16000, 0.6, 4, 60, 25, 60, 0, 0, 0, 0)];
T2 = make_fake_openephys(fullfile(root, 'Dataset2'), cfg, true);

for d = 1:2
    DS(d).name = sprintf('Synthetic %d', d); DS(d).tag = sprintf('syn%d', d);
    DS(d).dataDir = fullfile(root, sprintf('Dataset%d', d));
    DS(d).stimFile = fullfile(DS(d).dataDir, 'stimulus.m');
    DS(d).eventsFile = fullfile(DS(d).dataDir, 'all_channels.events');
end
DS(1).chanMapFile = fullfile(DS(1).dataDir, 'chanMap.mat');
DS(2).chanMapFile = fullfile(DS(2).dataDir, 'chanMap.m');

P = sort_defaults();
O = ana_defaults();
O.outDir = fullfile(root, 'output');
A1 = pipeline_dataset(DS(1), P, O);
A2 = pipeline_dataset(DS(2), P, O);
compare_datasets({A1.R, A2.R}, {A1.units, A2.units}, {A1.P, A2.P}, {DS.name}, O, ...
                 fullfile(O.outDir, 'dataset_comparison.png'), {'single'});

%% ---------------- Checks ----------------
pass = {}; fail = {};
Res = {A1, A2}; Tr = {T1, T2};
steps = [0.25 0.5];
thrTrue = {[], [70 50 NaN 70]};
match = cell(1, 2);
for d = 1:2
    A = Res{d}; T = Tr{d};
    fprintf('\n===== Checks: %s =====\n', DS(d).name);
    fprintf('%7s %6s %6s %7s %9s %8s\n', 'neuron', 'nTrue', 'unit', 'recall', 'precision', 'label');
    match{d} = zeros(1, numel(T.spikes));
    for k = 1:numel(T.spikes)
        s = T.spikes{k}; best = 0; bu = 0; bp = 0;
        for u = 1:numel(A.units)
            f = A.units(u).spikes(:);
            hit = sum(match_times(s, f, 15));
            if hit > best, best = hit; bu = u; bp = sum(match_times(f, s, 15)) / numel(f); end
        end
        rec = best / numel(s);
        lab = '-'; if bu > 0, lab = A.units(bu).label; end
        fprintf('%7d %6d %6d %7.2f %9.2f %8s\n', k, numel(s), bu, rec, bp, lab);
        if T.neurons(k).amp >= 80
            [pass, fail] = check(rec >= 0.8 && bp >= 0.8, sprintf('neuron %d sorted as U%d (recall %.2f, precision %.2f)', k, bu, rec, bp), pass, fail);
            [pass, fail] = check(bu > 0 && strcmp(lab, 'single'), sprintf('neuron %d labelled single (got %s)', k, lab), pass, fail);
            match{d}(k) = bu;
        end
    end
    for k = 1:numel(T.spikes)
        u = match{d}(k);
        if u == 0 || T.neurons(k).peak == 0, continue; end
        r = A.R(u);
        [pass, fail] = check(abs(log2(r.bfHz / T.neurons(k).bf)) <= steps(d) + 1e-6, ...
            sprintf('neuron %d BF %.0f Hz (true %.0f Hz)', k, r.bfHz, T.neurons(k).bf), pass, fail);
        if d == 2
            [pass, fail] = check(r.thresholdDb == thrTrue{2}(k), sprintf('neuron %d threshold %g dB (true %g dB)', k, r.thresholdDb, thrTrue{2}(k)), pass, fail);
        end
    end
end
u3 = match{1}(3); u4 = match{1}(4);
k = [];
if ~isempty(A1.P)
    k = find(([A1.P.ui] == u3 & [A1.P.uj] == u4) | ([A1.P.ui] == u4 & [A1.P.uj] == u3));
end
if isempty(k)
    [pass, fail] = check(false, 'neuron 3 -> neuron 4 pair analysed', pass, fail);
else
    [pass, fail] = check(strcmp(A1.P(k).class, sprintf('excitatory U%d->U%d', u3, u4)), ...
        sprintf('connection neuron 3 -> neuron 4 found: %s at %.1f ms', A1.P(k).class, A1.P(k).peakLagMs), pass, fail);
end
if u3 > 0
    [pass, fail] = check(~isnan(A1.R(u3).fMaxLockHz), sprintf('neuron 3 phase-locks (up to %.0f Hz)', A1.R(u3).fMaxLockHz), pass, fail);
end
[pass, fail] = check(numel(A2.TR.trial) == 197, sprintf('missing TTL pulse handled (%d trials)', numel(A2.TR.trial)), pass, fail);

fprintf('\n===== %d passed, %d failed =====\n', numel(pass), numel(fail));
for k = 1:numel(fail), fprintf('  FAIL: %s\n', fail{k}); end
fprintf('Figures from the test are in %s\n', O.outDir);
