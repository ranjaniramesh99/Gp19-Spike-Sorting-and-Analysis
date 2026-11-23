function S = load_stimulus(stimFile)
% LOAD_STIMULUS  Get a dataset's stimulus struct (the one with fields
% stimulus_ch1 and data) from its stimulus.m, whether that file is a
% function returning the struct (as in the course data), a script leaving
% it in ans, or a script defining it as a named variable.
V = eval_script_file(stimFile);
if isfield(V, 'stimulus_ch1') && isfield(V, 'data') && ~isfield(V, 'ans')
    S = V;                                   % script that defines the fields directly
    return;
end
f = fieldnames(V);
for k = 1:numel(f)
    v = V.(f{k});
    if isstruct(v) && isscalar(v) && isfield(v, 'stimulus_ch1') && isfield(v, 'data')
        S = v;
        return;
    end
end
error('load_stimulus: %s did not produce a struct with stimulus_ch1 and data.', stimFile);
end
