function TR = make_trial_table(S, ev, O)
% MAKE_TRIAL_TABLE  One row per trial: when the tone started and what it was.
%   S  : the struct produced by running stimulus.m
%   ev : path to all_channels.events, or a struct with fields
%        ts (s), eventType, eventId (as returned by load_open_ephys_data)
%   O  : options (uses O.addStimDelay)
% Returns a struct of column vectors (works in MATLAB and Octave):
%   trial, stimNum, rep, freqHz, attnDb, levelDb, durMs, delayMs, ttlSec, onsetSec
% plus TR.info with alignment checks.
%
% Alignment: the k-th TTL rising edge is matched to the k-th trial in time
% order. The intervals between trials are compared on both clocks; if the
% counts differ, the offset that best matches the intervals is used.
if nargin < 3, O = ana_defaults(); end

if ischar(ev)
    [~, ts, info] = load_open_ephys_data(ev);
    ev = struct('ts', ts(:), 'eventType', info.eventType(:), 'eventId', info.eventId(:));
end
isTTL = ev.eventType(:) == 3;
rise = ev.ts(isTTL & ev.eventId(:) == 1);
fall = ev.ts(isTTL & ev.eventId(:) == 0);
rise = sort(rise(:)); fall = sort(fall(:));

% One row per trial (S.data has one row per (trial, ch_num))
d = S.data;
[~, first] = unique(d(:, 1:2), 'rows', 'first');
tr = d(first, :);
[~, o] = sort(tr(:, 4));
tr = tr(o, :);
nT = size(tr, 1);
nR = numel(rise);

% Match trials to TTL pulses
dStim = diff(tr(:, 4)) / 1e6;     % s
dTTL = diff(rise);
off = 0;
if nR ~= nT
    warning('make_trial_table:count', '%d trials in stimulus file but %d TTL pulses.', nT, nR);
    best = Inf;
    for oo = -10:10
        k = (1:nT-1)';
        j = k + oo;
        ok = j >= 1 & j <= nR - 1;
        if sum(ok) < 10, continue; end
        m = median(abs(dTTL(j(ok)) - dStim(k(ok))));
        if m < best, best = m; off = oo; end
    end
    fprintf('  Best alignment: trial k <-> TTL pulse k%+d\n', off);
end
k = (1:nT)';
j = k + off;
valid = j >= 1 & j <= nR;
k = k(valid); j = j(valid);
ttl = rise(j);
if numel(k) > 1
    mis = abs(diff(ttl) - diff(tr(k, 4)) / 1e6) * 1000;
else
    mis = NaN;
end

% Stimulus parameters of each trial
st = S.stimulus_ch1;
nK = numel(k);
freq = nan(nK, 1); attn = nan(nK, 1); dur = nan(nK, 1); delay = nan(nK, 1);
for q = 1:nK
    sn = tr(k(q), 1);
    row = find(st(:, 1) == sn, 1);
    if isempty(row), row = sn; end
    attn(q)  = st(row, 3);
    delay(q) = st(row, 7);
    freq(q)  = st(row, 8);
    dur(q)   = st(row, 10);
end
if all(isnan(attn)) && isfield(S, 'attenuation_ch1')
    attn = S.attenuation_ch1(tr(k, 1)); attn = attn(:);
end
level = nan(nK, 1);
if isfield(S, 'ampl_dBSPL_at_1000Hz_0dB_att')
    level = S.ampl_dBSPL_at_1000Hz_0dB_att - attn;
end

% TTL pulse width (to tell whether the pulse marks the tone itself)
pw = nan(nK, 1);
for q = 1:nK
    nf = fall(find(fall > ttl(q), 1));
    if ~isempty(nf), pw(q) = (nf - ttl(q)) * 1000; end
end

TR.trial    = (1:nK)';
TR.stimNum  = tr(k, 1);
TR.rep      = tr(k, 2);
TR.freqHz   = freq;
TR.attnDb   = attn;
TR.levelDb  = level;
TR.durMs    = dur;
TR.delayMs  = delay;
TR.ttlSec   = ttl;
TR.onsetSec = ttl + O.addStimDelay * delay / 1000;

TR.info.nTrialsFile   = nT;
TR.info.nTTL          = nR;
TR.info.offset        = off;
TR.info.itiMismatchMs = [median(mis) max(mis)];
TR.info.pulseWidthMs  = median(pw(~isnan(pw)));
TR.info.addStimDelay  = O.addStimDelay;
if isfield(S, 'pre_stimulus_record_time'),  TR.info.preRecord  = S.pre_stimulus_record_time;  end
if isfield(S, 'post_stimulus_record_time'), TR.info.postRecord = S.post_stimulus_record_time; end
if isfield(S, 'presentation_mode'),         TR.info.mode       = S.presentation_mode;         end

fprintf('Trial table: %d trials (%d in stimulus file, %d TTL pulses)\n', nK, nT, nR);
fprintf('  Inter-trial interval mismatch TTL vs stimulus file: median %.2f ms, max %.2f ms\n', ...
        TR.info.itiMismatchMs(1), TR.info.itiMismatchMs(2));
fprintf('  %d frequencies (%.0f - %.0f Hz), %d level(s), tone duration %s ms\n', ...
        numel(unique(freq)), min(freq), max(freq), numel(unique(attn)), mat2str(unique(dur)'));
fprintf('  TTL pulse width median %.1f ms; tone duration median %.1f ms; delay median %.1f ms\n', ...
        TR.info.pulseWidthMs, median(dur), median(delay));
if TR.info.itiMismatchMs(2) > 5
    warning('make_trial_table:align', 'Intervals disagree by up to %.1f ms: check the alignment.', TR.info.itiMismatchMs(2));
end
end
