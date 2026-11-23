%% test_analysis_synthetic.m
% Runs steps 4, 6-7 and 8 on two synthetic datasets whose answers are known,
% and checks the results. Run this first: if everything says PASS, the code
% works on your MATLAB installation. No real data is used.
%   Dataset A: 21 frequencies, one sound level (like your dataset 1).
%              5 neurons: tuned at known BFs, neuron 3 phase-locks to tones
%              up to 2.5 kHz, neuron 4 receives a connection from neuron 3
%              (2 ms lag), neuron 5 is small (low SNR). Plus a contaminated
%              copy of neuron 2 and a "unit" of random times.
%   Dataset B: 11 frequencies x 3 levels (90/70/50 dB SPL), known thresholds;
%              the first TTL pulse is missing, to test the trial alignment.
clear; close all;
if exist('OCTAVE_VERSION', 'builtin'), pkg load statistics; pkg load signal; end
here = fileparts(mfilename('fullpath'));
if isempty(here), here = pwd; end
addpath(here);
O = ana_defaults();
O.outDir = fullfile(here, 'synthetic_test_output');
nrn = @(x, y, amp, width, bf, bw, spont, peak, lat, thr, lock, postOf, prob, lag) struct( ...
    'x', x, 'y', y, 'z', 20, 'amp', amp, 'width', width, 'bf', bf, 'bwOct', bw, 'spont', spont, ...
    'peak', peak, 'latMs', lat, 'thrDb', thr, 'lockMaxHz', lock, 'postOf', postOf, ...
    'postProb', prob, 'postLagMs', lag);
pass = {}; fail = {};

%% ---------------- Dataset A ----------------
cfg = struct('seed', 1, 'freqs', 1000 * 2.^(0:0.25:5), 'attn', 0, 'reps', 8, 'durMs', 100, ...
             'itiS', 0.5, 'noiseSd', 8, 'contaminate', 2, 'noiseUnit', true, 'dropFirstTTL', false);
cfg.neurons = [nrn(30, 30, 150, 0.15, 4000, 0.5, 3, 80, 15, 0, 0, 0, 0, 0), ...
               nrn(70, 60, 120, 0.25, 12000, 0.6, 5, 60, 20, 0, 0, 0, 0, 0), ...
               nrn(40, 95, 110, 0.18, 1500, 0.6, 4, 70, 18, 0, 2500, 0, 0, 0), ...
               nrn(20, 110, 100, 0.22, 8000, 0.5, 4, 50, 22, 0, 0, 3, 0.3, 2), ...
               nrn(80, 20, 25, 0.20, 6000, 0.6, 8, 30, 25, 0, 0, 0, 0, 0)];
E = make_synthetic_experiment(cfg);
D = struct('name', 'Synthetic A', 'tag', 'synA', 'units', E.units, 'X', E.X, 'sig', E.sig, ...
           'xs', E.xs, 'ys', E.ys, 'FS', E.FS, 't0', E.t0, 'S', E.S, 'ev', E.ev);
A = analyze_dataset(D, O);
clear D;
truth = E.truth; clear E;

fprintf('\n===== Checks: dataset A =====\n');
lab = {A.units.label};
expect = {'single', 'single', 'single', 'single', 'multi', 'multi', 'noise'};
for u = 1:numel(expect)
    [pass, fail] = check(strcmp(lab{u}, expect{u}), sprintf('U%d labelled %s (got %s)', u, expect{u}, lab{u}), pass, fail);
end
step = 0.25;
for u = 1:4
    r = A.R(u);
    err = abs(log2(r.bfHz / truth(u).bf));
    [pass, fail] = check(err <= step + 1e-6, sprintf('U%d BF %.0f Hz vs true %.0f Hz', u, r.bfHz, truth(u).bf), pass, fail);
    [pass, fail] = check(abs(r.latencyMs - truth(u).latMs) <= 4, sprintf('U%d latency %.1f ms vs true %.0f ms', u, r.latencyMs, truth(u).latMs), pass, fail);
    [pass, fail] = check(r.responsive, sprintf('U%d responsive', u), pass, fail);
end
r3 = A.R(3);
[pass, fail] = check(~isnan(r3.fMaxLockHz) && r3.fMaxLockHz <= 2600 && r3.fMaxLockHz >= 1400, ...
    sprintf('U3 phase-locks up to %.0f Hz (true 2500)', r3.fMaxLockHz), pass, fail);
[pass, fail] = check(isnan(A.R(1).vsBest), 'U1 (not phase-locked) has no significant VS', pass, fail);
cls = {A.P.class};
k34 = find([A.P.ui] == 3 & [A.P.uj] == 4);
if isempty(k34)
    [pass, fail] = check(false, 'U3->U4 pair analysed (U3 or U4 not a single unit)', pass, fail);
else
    [pass, fail] = check(strcmp(cls{k34}, 'excitatory U3->U4') && abs(A.P(k34).peakLagMs - 2) <= 0.5, ...
        sprintf('U3->U4 connection found (%s at %.1f ms)', cls{k34}, A.P(k34).peakLagMs), pass, fail);
end
others = setdiff(1:numel(A.P), k34);
[pass, fail] = check(all(strcmp(cls(others), 'none')), sprintf('no false connections among the other %d pairs', numel(others)), pass, fail);
ag = [A.units.agreement];
[pass, fail] = check(all(ag(1:4) > 0.5), sprintf('second sorter agrees on U1-U4 (%s)', mat2str(round(ag(1:4) * 100) / 100)), pass, fail);
[pass, fail] = check(A.TR.info.itiMismatchMs(2) < 1, 'trial table aligned (dataset A)', pass, fail);

%% ---------------- Dataset B ----------------
cfg = struct('seed', 2, 'freqs', 1000 * 2.^(0:0.5:5), 'attn', [0 20 40], 'reps', 6, 'durMs', 100, ...
             'itiS', 0.5, 'noiseSd', 8, 'contaminate', 1, 'noiseUnit', false, 'dropFirstTTL', true);
cfg.neurons = [nrn(30, 40, 140, 0.15, 6000, 0.6, 3, 80, 16, 60, 0, 0, 0, 0), ...
               nrn(70, 90, 120, 0.22, 3000, 0.6, 4, 70, 20, 40, 0, 0, 0, 0), ...
               nrn(40, 20, 110, 0.20, 3000, 0.6, 6, 0, 20, 0, 0, 0, 0, 0), ...
               nrn(60, 110, 100, 0.25, 16000, 0.6, 4, 60, 25, 60, 0, 0, 0, 0)];
E = make_synthetic_experiment(cfg);
D = struct('name', 'Synthetic B', 'tag', 'synB', 'units', E.units, 'X', E.X, 'sig', E.sig, ...
           'xs', E.xs, 'ys', E.ys, 'FS', E.FS, 't0', E.t0, 'S', E.S, 'ev', E.ev);
B = analyze_dataset(D, O);
clear D; truth = E.truth; clear E;

fprintf('\n===== Checks: dataset B =====\n');
[pass, fail] = check(numel(B.TR.trial) == 197 && B.TR.info.offset == -1, ...
    sprintf('missing TTL handled: %d trials, offset %d', numel(B.TR.trial), B.TR.info.offset), pass, fail);
[pass, fail] = check(B.TR.info.itiMismatchMs(2) < 1, 'trial table aligned (dataset B)', pass, fail);
thrTrue = [70 50 NaN 70];
for u = [1 2 4]
    [pass, fail] = check(B.R(u).thresholdDb == thrTrue(u), sprintf('U%d threshold %g dB vs true %g dB', u, B.R(u).thresholdDb, thrTrue(u)), pass, fail);
    [pass, fail] = check(abs(log2(B.R(u).cfHz / truth(u).bf)) <= 0.5 + 1e-6, sprintf('U%d CF %.0f Hz vs true %.0f Hz', u, B.R(u).cfHz, truth(u).bf), pass, fail);
end
[pass, fail] = check(~B.R(3).responsive, 'U3 (untuned) not responsive', pass, fail);
[pass, fail] = check(strcmp(B.units(5).label, 'multi'), sprintf('contaminated unit labelled multi (got %s)', B.units(5).label), pass, fail);

%% ---------------- Comparison ----------------
compare_datasets({A.R, B.R}, {A.units, B.units}, {A.P, B.P}, {'Synthetic A', 'Synthetic B'}, O, ...
                 fullfile(O.outDir, 'dataset_comparison.png'), {'single'});

fprintf('\n===== %d passed, %d failed =====\n', numel(pass), numel(fail));
for k = 1:numel(fail), fprintf('  FAIL: %s\n', fail{k}); end
