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
tr = d(sort(first), :); % preserve first appearance, not numeric stimulus ID
noClock = all(tr(:,4) == -1);
if noClock
    if ~isfield(O,'allowOrderOnlyTTL') || ~isequal(O.allowOrderOnlyTTL,true)
        error('No stimulus timestamps. Review chronological file order and explicitly enable allowOrderOnlyTTL.');
    end
    % A trial must occur in one contiguous block of rows.
    starts = [true; any(diff(d(:,1:2),1,1) ~= 0,2)];
    if ~isequal(d(starts,1:2),tr(:,1:2)) || any(d(:,4) ~= -1)
        error('Trial rows are not contiguous or timestamp sentinel is inconsistent.');
    end
    if numel(rise) ~= size(tr,1) || numel(fall) ~= numel(rise)
        error('Order-only alignment requires equal trial, rising-edge and falling-edge counts.');
    end
    if isfield(O,'ttlOffset') && ~isempty(O.ttlOffset) && O.ttlOffset ~= 0
        error('Order-only alignment cannot use a nonzero offset.');
    end
    if O.addStimDelay, error('Order-only mode requires TTL tone onset, not an assumed delay.'); end
    if any(~isfinite(fall)) || any(fall <= rise) || any(fall(1:end-1) >= rise(2:end))
        error('TTL pulses do not form nonoverlapping rise/fall pairs.');
    end
else
    [~, o] = sort(tr(:, 4));
    tr = tr(o, :);
    if any(~isfinite(tr(:,4))) || any(tr(:,4)<0) || any(diff(tr(:,4))<=0)
        error('Invalid or non-increasing stimulus timestamps.');
    end
end
nT = size(tr, 1);
nR = numel(rise);

% Match trials to TTL pulses
dStim = diff(tr(:, 4)) / 1e6;     % s
dTTL = diff(rise);
if nR == 0 || nT == 0, error('No TTL pulses or stimulus trials.'); end
if any(~isfinite(rise)) || any(diff(rise)<=0), error('Invalid/duplicate TTL rise times.'); end
off = 0;
if ~isfield(O,'ttlOffset'), O.ttlOffset=[]; end
if ~isfield(O,'maxTTLErrorMs'), O.maxTTLErrorMs=5; end
if ~isempty(O.ttlOffset)
    off=O.ttlOffset;
    assert(isscalar(off) && isfinite(off) && off==round(off),'Invalid TTL offset');
elseif nR ~= nT
    warning('make_trial_table:count', '%d trials in stimulus file but %d TTL pulses.', nT, nR);
    candidates = [];
    for oo = -10:10
        k = (1:nT-1)';
        j = k + oo;
        ok = j >= 1 & j <= nR - 1;
        if sum(ok) < 10, continue; end
        m = max(abs(dTTL(j(ok)) - dStim(k(ok))));
        if sum(ok)+1 == min(nR,nT) && m*1000 <= O.maxTTLErrorMs
            candidates(end+1)=oo; %#ok<AGROW>
        end
    end
    if numel(candidates) ~= 1
        error('TTL alignment ambiguous or internal pulse missing. Inspect events and set a verified offset only for end omissions.');
    end
    off=candidates(1);
    fprintf('  Best alignment: trial k <-> TTL pulse k%+d\n', off);
end
k = (1:nT)';
j = k + off;
valid = j >= 1 & j <= nR;
k = k(valid); j = j(valid);
ttl = rise(j);
if noClock
    mis = NaN;
elseif numel(k) > 1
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
    if isempty(row), error('Unknown stimulus ID %g.',sn); end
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
if O.addStimDelay
    if any(~isfinite(delay) | delay < 0), error('Invalid stimulus delay.'); end
    TR.onsetSec = ttl + delay/1000;
else
    TR.onsetSec = ttl;
end
if noClock
    if any(~isfinite(pw)) || any(abs(pw-dur)>O.maxTTLErrorMs)
        error('Order-only alignment: TTL pulse widths disagree with tone durations.');
    end
    warning('make_trial_table:orderOnly','Trial order assumed chronological; independent timestamp agreement unavailable.');
end

TR.info.orderOnly = noClock;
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
if noClock
    fprintf('  Order-only alignment: stimulus timestamps unavailable; pulse widths checked.\n');
else
    fprintf('  Inter-trial interval mismatch TTL vs stimulus file: median %.2f ms, max %.2f ms\n', ...
        TR.info.itiMismatchMs(1), TR.info.itiMismatchMs(2));
end
fprintf('  %d frequencies (%.0f - %.0f Hz), %d level(s), tone duration %s ms\n', ...
        numel(unique(freq)), min(freq), max(freq), numel(unique(attn)), mat2str(unique(dur)'));
fprintf('  TTL pulse width median %.1f ms; tone duration median %.1f ms; delay median %.1f ms\n', ...
        TR.info.pulseWidthMs, median(dur), median(delay));
if isempty(k) || any(~isfinite(freq) | freq<=0 | ~isfinite(dur) | dur<=0 | ~isfinite(attn))
    error('Invalid stimulus metadata or empty alignment.');
end
if ~noClock && TR.info.itiMismatchMs(2) > O.maxTTLErrorMs
    error('TTL intervals disagree by %.1f ms: inspect alignment.',TR.info.itiMismatchMs(2));
end
end
