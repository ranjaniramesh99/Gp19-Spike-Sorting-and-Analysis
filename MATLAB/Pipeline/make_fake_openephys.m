function truth = make_fake_openephys(outDir, cfg, chanMapAsM)
% MAKE_FAKE_OPENEPHYS  Write a synthetic dataset in the real file formats
% (*_CH#.continuous, all_channels.events, chanMap .mat or .m, stimulus.m)
% from make_synthetic_experiment, for testing the whole pipeline.
% Adds slow "LFP", 60 Hz and noise shared by all channels to the raw signal
% (removed by the filter and the median reference), a shuffled channel map
% and two unconnected channels. Returns the ground truth (planted neurons,
% their spike samples and the recording length).
E = make_synthetic_experiment(cfg);
if ~exist(outDir, 'dir'), mkdir(outDir); end
FS = E.FS; nSites = size(E.X, 1);
nRec = floor(E.nS / 1024); nS = nRec * 1024;

perm = randperm(nSites + 2);                 % site i is recorded on file CH perm(i)
chanMap = perm; xcoords = [E.xs; 0; 0]'; ycoords = [E.ys; 400; 420]';
connected = [true(1, nSites) false false]; fs = FS;
if chanMapAsM
    fid = fopen(fullfile(outDir, 'chanMap.m'), 'w');
    fprintf(fid, 'chanMap = %s;\nxcoords = %s;\nycoords = %s;\nconnected = logical(%s);\nfs = %d;\n', ...
        mat2str(chanMap), mat2str(xcoords), mat2str(ycoords), mat2str(double(connected)), fs);
    fclose(fid);
else
    save(fullfile(outDir, 'chanMap.mat'), 'chanMap', 'xcoords', 'ycoords', 'connected', 'fs');
end

bitVolts = 0.195;
tt = (0:nS-1) / FS;
[b, a] = butter(2, [300 6000] / (FS / 2), 'bandpass');
common = filtfilt(b, a, randn(1, nS)); common = 4 * common / std(common);   % shared in-band noise
for ch = 1:nSites + 2
    site = find(chanMap == ch);
    if site <= nSites
        x = double(E.X(site, 1:nS)) + common + 60 * sin(2 * pi * 5 * tt + site) + 20 * sin(2 * pi * 60 * tt);
    else
        x = 5 * randn(1, nS);
    end
    q = int16(round(x / bitVolts));
    fid = fopen(fullfile(outDir, sprintf('100_CH%d.continuous', ch)), 'w');
    hdr = sprintf(['header.format = ''Open Ephys Data Format''; header.version = 0.4; header.header_bytes = 1024; ' ...
        'header.description = ''synthetic''; header.date_created = ''1-Jan-2026''; header.channel = ''CH%d''; ' ...
        'header.channelType = ''Continuous''; header.sampleRate = %d; header.blockLength = 1024; ' ...
        'header.bufferSize = 1024; header.bitVolts = %g;'], ch, FS, bitVolts);
    fwrite(fid, [hdr, repmat(' ', 1, 1024 - numel(hdr))], 'char*1');
    ts0 = round(E.t0 * FS);
    for r = 1:nRec
        fwrite(fid, ts0 + (r - 1) * 1024, 'int64', 0, 'l');
        fwrite(fid, 1024, 'uint16', 0, 'l');
        fwrite(fid, r - 1, 'uint16', 0, 'l');
        fwrite(fid, q((r - 1) * 1024 + (1:1024)), 'int16', 0, 'b');
        fwrite(fid, [0 1 2 3 4 5 6 7 8 255], 'uint8');
    end
    fclose(fid);
end

fid = fopen(fullfile(outDir, 'all_channels.events'), 'w');
hdr = sprintf(['header.format = ''Open Ephys Data Format''; header.version = 0.4; header.header_bytes = 1024; ' ...
    'header.description = ''synthetic''; header.date_created = ''1-Jan-2026''; header.channel = ''Events''; ' ...
    'header.channelType = ''Event''; header.sampleRate = %d; header.blockLength = 1024; header.bufferSize = 1024;'], FS);
fwrite(fid, [hdr, repmat(' ', 1, 1024 - numel(hdr))], 'char*1');
for k = 1:numel(E.ev.ts)
    fwrite(fid, round(E.ev.ts(k) * FS), 'int64', 0, 'l');
    fwrite(fid, 0, 'int16');
    fwrite(fid, 3, 'uint8'); fwrite(fid, 100, 'uint8'); fwrite(fid, E.ev.eventId(k), 'uint8'); fwrite(fid, 0, 'uint8');
    fwrite(fid, 0, 'uint16');
end
fclose(fid);

S = E.S;                                     % stimulus.m is a function returning the struct, like the real file
fid = fopen(fullfile(outDir, 'stimulus.m'), 'w');
fprintf(fid, 'function s_ = stimulus\n%% synthetic stimulus file\ns_ = struct();\n');
fn = fieldnames(S);
for k = 1:numel(fn)
    v = S.(fn{k});
    if ischar(v), fprintf(fid, 's_.%s = ''%s'';\n', fn{k}, v);
    else, fprintf(fid, 's_.%s = %s;\n', fn{k}, mat2str(v, 10)); end
end
fprintf(fid, 'end\n');
fclose(fid);

truth.neurons = E.truth;
truth.spikes = cell(numel(E.truth), 1);
for k = 1:numel(E.truth)
    s = E.units(k).spikes;
    truth.spikes{k} = s(s <= nS - 60);
end
truth.nS = nS; truth.FS = FS; truth.t0 = E.t0;
fprintf('Wrote synthetic dataset to %s (%.0f s)\n', outDir, nS / FS);
end
