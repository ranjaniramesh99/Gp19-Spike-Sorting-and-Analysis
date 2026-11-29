function [DS, toolsDir] = project_paths(here)
% Edit root to point to your uploaded Neuro_26_Proj folder.
root = fullfile(here, '..', '..');
toolsDir = fullfile(here, 'OpenEphys');
for d = 1:2
    n = 36+d;
    base = fullfile(root, 'Group 19', sprintf('Set %d', n));
    DS(d).name = sprintf('Set %d', n);
    DS(d).tag = sprintf('ds%d', n);
    DS(d).dataDir = fullfile(base, 'Spike Data');
    DS(d).chanMapFile = fullfile(base, 'chanMap.mat');
    DS(d).stimFile = fullfile(base, 'stimuli.m');
    DS(d).eventsFile = fullfile(DS(d).dataDir, 'all_channels.events');
    DS(d).sortFile = fullfile(here,'pipeline_output',DS(d).tag,[DS(d).tag '_sorting_results.mat']);
end
end
