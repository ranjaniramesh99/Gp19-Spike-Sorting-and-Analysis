function O = merge_opts(O, opts)
% MERGE_OPTS  Copy every field of opts over the defaults in O.
if nargin < 2 || isempty(opts), return; end
f = fieldnames(opts);
for k = 1:numel(f)
    O.(f{k}) = opts.(f{k});
end
end
