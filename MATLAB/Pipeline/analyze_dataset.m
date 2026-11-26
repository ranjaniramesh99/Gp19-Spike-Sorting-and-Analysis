function A = analyze_dataset(D, O)
% ANALYZE_DATASET  Steps 4, 6-7 and 8 for one dataset.
% D fields:
%   name, tag      display name ('Dataset 1') and short file tag ('ds1')
%   units          sorted units: .spikes (sample indices into X) and/or
%                  .spikeTimesSec (Open Ephys clock, s)
%   X, sig, xs, ys filtered data (sites x samples), noise sigma, positions
%   FS, t0         sampling rate; Open Ephys time of sample 1 (s)
%   S              struct from stimulus.m
%   ev             path to all_channels.events (or events struct)
%   evAll          optional: all detected events, struct with t (samples)
%                  and c (home site), from step 2 of the sorter
if ~isfield(D, 'evAll'), D.evAll = []; end
O.t0 = D.t0;
out = fullfile(O.outDir, D.tag);
if ~exist(out, 'dir'), mkdir(out); end
fprintf('\n================ %s ================\n', D.name);

% ---------- Step 4: quality ----------
fprintf('\n--- Step 4: unit quality ---\n');
[units, Q] = unit_quality(D.units, D.X, D.sig, D.xs, D.ys, D.FS, O, D.evAll);
fprintf('\n--- Step 4: second sorter for comparison ---\n');
units2 = second_sorter_kmeans(D.X, D.sig, D.xs, D.ys, D.FS, O);
C = compare_sortings(units, units2, D.FS, O, fullfile(out, 'step4_sorter_agreement.png'), ...
                     {'main sorter', 'NEO + k-means'});
for u = 1:numel(units), units(u).agreement = C.bestScore(u); end
plot_quality_summary(units, O, fullfile(out, 'step4_quality_summary.png'), D.name, [units.agreement]);
for u = 1:min(numel(units), O.maxCards)
    plot_unit_card(units(u), u, D.xs, D.ys, D.FS, O, fullfile(out, 'units', sprintf('unit%02d_quality.png', u)), D.name);
end

% ---------- Steps 6-7: responses ----------
fprintf('\n--- Steps 6-7: stimulus responses ---\n');
TR = make_trial_table(D.S, D.ev, O);
TR = restrict_trials(TR,D.t0,D.t0+(size(D.X,2)-1)/D.FS,O);
[R, F] = stimulus_responses(units, TR, O);
for k = 1:min(numel(R), O.maxCards)
    if strcmp(R(k).label, 'noise'), continue; end
    plot_unit_responses(R(k), F, O, fullfile(out, 'units', sprintf('unit%02d_responses.png', R(k).unit)), D.name);
end
plot_response_summary(R, F, O, fullfile(out, 'step7_summary_single_units.png'), D.name, {'single'});
plot_response_summary(R, F, O, fullfile(out, 'step7_summary_all_units.png'), D.name, {'single', 'multi'});

% ---------- Step 8: cross-correlograms ----------
fprintf('\n--- Step 8: cross-correlograms ---\n');
[P, selU] = unit_crosscorr(units, TR, O);
plot_crosscorr(P, units, selU, O, fullfile(out, 'step8_ccg'), D.name);

export_tables(units, R, P, out, D.tag);
A.name = D.name; A.tag = D.tag;
A.units = rmfield_safe(units, {'tmpl'});
A.Q = Q; A.C = C; A.units2 = units2; A.TR = TR; A.R = R; A.F = F; A.P = P; A.selU = selU;
fprintf('\nFigures and tables for %s saved in %s\n', D.name, out);
end

function s = rmfield_safe(s, f)
for k = 1:numel(f)
    if isfield(s, f{k}), s = rmfield(s, f{k}); end
end
end
