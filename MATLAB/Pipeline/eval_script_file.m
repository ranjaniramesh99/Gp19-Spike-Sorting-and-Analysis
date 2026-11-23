function V = eval_script_file(file)
% EVAL_SCRIPT_FILE  Execute a .m file (script or function) and return what it
% produces as fields of the struct V.
%  - Function file (its first line of code starts with "function"), such as
%    "function s = stimulus": it is called with no inputs from its own
%    folder. Its output is returned as V.ans; if the output is a struct, its
%    fields are also copied into V. MATLAB's memory of that function name is
%    cleared first, so each dataset's own file is used even though they
%    share the same name.
%  - Script: its text is evaluated here and every variable it creates is
%    returned. Unlike run(), this works when a variable has the same name as
%    the file (e.g. "chanMap = ..." inside chanMap.m). If evaluation fails
%    (e.g. a script with local functions), the script is run instead.
if ~exist(file, 'file'), error('File not found: %s', file); end
txt = fileread(file);
[folder, name] = fileparts(file);
if isempty(folder), folder = pwd; end
if starts_with_function(txt)
    V = call_function_file(folder, name);
else
    try
        V = eval_text__(txt);
    catch
        V = run_script__(file);
    end
end
end

% ----------------------------------------------------------------------
function tf = starts_with_function(txt)
lines = regexp(txt, '\r?\n', 'split');
tf = false; inBlock = false;
for k = 1:numel(lines)
    s = strtrim(lines{k});
    if strcmp(s, '%{'), inBlock = true; continue; end
    if inBlock
        if strcmp(s, '%}'), inBlock = false; end
        continue;
    end
    if isempty(s) || s(1) == '%', continue; end
    tf = ~isempty(regexp(s, '^function[\s\[]', 'once'));
    return;
end
end

function V = call_function_file(folder, name)
old = pwd;
cd(folder);
restore = onCleanup(@() cd(old)); %#ok<NASGU>
clear(name);                       % forget a same-named function from another dataset
out = feval(name);
V = struct('ans', {out});
if isstruct(out) && isscalar(out)
    f = fieldnames(out);
    for k = 1:numel(f)
        if ~isfield(V, f{k}), V.(f{k}) = out.(f{k}); end
    end
end
end

function V__ = eval_text__(TEXT__)
eval(TEXT__);
NAMES__ = who;
V__ = struct();
for K__ = 1:numel(NAMES__)
    if ~strcmp(NAMES__{K__}, 'TEXT__')
        V__.(NAMES__{K__}) = eval(NAMES__{K__});
    end
end
end

function V__ = run_script__(FILE__)
run(FILE__);
NAMES__ = who;
V__ = struct();
for K__ = 1:numel(NAMES__)
    if ~strcmp(NAMES__{K__}, 'FILE__')
        V__.(NAMES__{K__}) = eval(NAMES__{K__});
    end
end
end
