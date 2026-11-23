function E = make_synthetic_experiment(cfg)
% MAKE_SYNTHETIC_EXPERIMENT  Fake recording + stimulus files with known
% answers, for testing the analysis code (no real data involved).
% Returns E with fields: X (filtered data, sites x samples), sig, xs, ys,
% FS, t0, nS, units (sorted units to analyse, with ground truth), S (like
% the struct from stimulus.m), ev (like all_channels.events), truth.
rng(cfg.seed);
FS = 30000; t0 = 7.5;                         % Open Ephys time of sample 1 (s)

% ---------- probe: 4 columns x 6 rows, checkerboard like the real probe ----------
xs = []; ys = [];
for x = [20 40 60 80]
    if any(x == [20 60]), y0 = 10; else, y0 = 20; end
    xs = [xs; x * ones(6, 1)]; ys = [ys; y0 + 20 * (0:5)']; %#ok<AGROW>
end
nSites = numel(xs);

% ---------- stimulus sequence ----------
[FF, AA] = meshgrid(cfg.freqs, cfg.attn);
stimFreq = FF(:); stimAttn = AA(:);
nStim = numel(stimFreq);
trStim = repmat((1:nStim)', cfg.reps, 1);
trRep = kron((1:cfg.reps)', ones(nStim, 1));
o = randperm(numel(trStim));
trStim = trStim(o); trRep = trRep(o);
nTr = numel(trStim);
iti = cfg.itiS + 0.1 * rand(nTr, 1);
onset = t0 + 1 + [0; cumsum(iti(1:end-1))];
dur = cfg.durMs;
T = onset(end) - t0 + 1.5;
nS = round(T * FS);
level = 90 - stimAttn(trStim);
freq = stimFreq(trStim);

% ---------- spike trains ----------
nN = numel(cfg.neurons);
spk = cell(nN, 1);
for k = 1:nN
    nr = cfg.neurons(k);
    % spontaneous
    n0 = poissrnd_simple(nr.spont * T);
    t = t0 + T * rand(n0, 1);
    % driven
    for q = 1:nTr
        g = 0;
        if level(q) >= nr.thrDb, g = min(1, 0.5 + (level(q) - nr.thrDb) / 40); end
        rate = nr.peak * exp(-(log2(freq(q) / nr.bf))^2 / (2 * nr.bwOct^2)) * g;
        nd = poissrnd_simple(rate * dur / 1000);
        td = onset(q) + (nr.latMs + dur * rand(nd, 1)) / 1000;
        if freq(q) <= nr.lockMaxHz && nd > 0
            cyc = round((td - onset(q)) * freq(q) - 0.25);
            td = onset(q) + (cyc + 0.25) / freq(q) + 0.0001 * randn(nd, 1);
        end
        t = [t; td]; %#ok<AGROW>
    end
    spk{k} = t;
end
for k = 1:nN                                   % connections, after own spikes exist
    nr = cfg.neurons(k);
    if nr.postOf > 0
        pre = spk{nr.postOf};
        s = pre(rand(size(pre)) < nr.postProb);
        spk{k} = [spk{k}; s + nr.postLagMs / 1000 + 0.0002 * randn(size(s))];
    end
end
samp = cell(nN, 1);
for k = 1:nN
    t = sort(spk{k});
    keep = true(size(t)); last = -Inf;
    for i = 1:numel(t)
        if t(i) - last < 0.002, keep(i) = false; else, last = t(i); end
    end
    s = round((t(keep) - t0) * FS) + 1;
    samp{k} = s(s > 60 & s < nS - 60);
end

% ---------- filtered noise + spike waveforms ----------
[b, a] = butter(2, [300 6000] / (FS / 2), 'bandpass');
X = zeros(nSites, nS, 'single');
for r = 1:nSites
    v = filtfilt(b, a, randn(1, nS));
    X(r, :) = single(v / std(v) * cfg.noiseSd);
end
tw = (-20:39);
tms = tw / FS * 1000;
for k = 1:nN
    nr = cfg.neurons(k);
    d = sqrt((xs - nr.x).^2 + (ys - nr.y).^2 + nr.z^2);
    ampS = nr.amp * (20 ./ max(d, 20)).^1.6;
    s = samp{k};
    jit = 0.9 + 0.2 * rand(numel(s), 1);
    idx = s + tw;
    for r = 1:nSites
        if ampS(r) < 1, continue; end
        far = min(d(r) / 80, 1);
        wf = -exp(-tms.^2 / (2 * nr.width^2)) + 0.35 * (1 + far) * exp(-(tms - 3.5 * nr.width - 0.15).^2 / (2 * (2.5 * nr.width)^2));
        wf = ampS(r) * wf / max(abs(wf));
        add = accumarray(idx(:), reshape(jit .* wf, [], 1), [nS 1])';
        X(r, :) = X(r, :) + single(add);
    end
end
sig = double(median(abs(X), 2) / 0.6745);

% ---------- "sorted" units: ground truth + a contaminated and a noise unit ----------
units = struct('spikes', {}, 'truth', {});
for k = 1:nN, units(end+1) = struct('spikes', samp{k}, 'truth', sprintf('neuron %d', k)); end %#ok<AGROW>
if cfg.contaminate > 0
    junk = round(sort(rand(round(20 * T), 1)) * (nS - 200)) + 100;
    s = unique([samp{cfg.contaminate}; junk]);
    units(end+1) = struct('spikes', s, 'truth', sprintf('neuron %d + 20 Hz random events', cfg.contaminate));
end
if cfg.noiseUnit
    s = unique(round(sort(rand(round(5 * T), 1)) * (nS - 200)) + 100);
    units(end+1) = struct('spikes', s, 'truth', 'random times (noise)');
end

% ---------- stimulus struct and events, in the real file formats ----------
st = zeros(nStim, 10);
st(:, 1) = (1:nStim)'; st(:, 2) = 1; st(:, 3) = stimAttn; st(:, 4) = cfg.reps;
st(:, 5) = dur; st(:, 7) = 0; st(:, 8) = stimFreq; st(:, 9) = 5; st(:, 10) = dur;
S.stimulus_ch1 = st;
S.attenuation_ch1 = stimAttn';
S.ampl_dBSPL_at_1000Hz_0dB_att = 90;
S.pre_stimulus_record_time = 100; S.post_stimulus_record_time = 200;
S.presentation_mode = 'Random';
S.nstim = nStim;
timeUs = (onset - t0) * 1e6 + 3.2e6;          % the stimulus PC has its own clock
S.data = zeros(nTr * 6, 4);
for q = 1:nTr
    S.data((q - 1) * 6 + (1:6), :) = [repmat([trStim(q) trRep(q)], 6, 1), (1:6)', repmat(timeUs(q), 6, 1)];
end
rise = onset; fall = onset + dur / 1000;
if cfg.dropFirstTTL, rise = rise(2:end); fall = fall(2:end); end
ts = [rise; fall]; id = [ones(size(rise)); zeros(size(fall))];
[ts, o] = sort(ts);
ev.ts = ts; ev.eventId = id(o); ev.eventType = 3 * ones(size(ts));

E.X = X; E.sig = sig; E.xs = xs; E.ys = ys; E.FS = FS; E.t0 = t0; E.nS = nS;
E.units = units; E.S = S; E.ev = ev; E.truth = cfg.neurons; E.onset = onset;
end

function n = poissrnd_simple(lambda)
% Poisson random number without the Statistics Toolbox
if lambda > 50
    n = max(0, round(lambda + sqrt(lambda) * randn));
    return;
end
L = exp(-lambda); n = 0; p = rand;
while p > L, n = n + 1; p = p * rand; end
end
