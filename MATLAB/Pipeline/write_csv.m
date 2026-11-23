function write_csv(fileName, header, rows)
% WRITE_CSV  Write a table to CSV. header: 1 x nCol cell of names.
% rows: nRow x nCol cell, entries numeric (scalar) or char.
folder = fileparts(fileName);
if ~isempty(folder) && ~exist(folder, 'dir'), mkdir(folder); end
fid = fopen(fileName, 'w');
if fid < 0, error('Cannot write %s', fileName); end
fprintf(fid, '%s\n', strjoin(header, ','));
for r = 1:size(rows, 1)
    parts = cell(1, size(rows, 2));
    for c = 1:size(rows, 2)
        v = rows{r, c};
        if ischar(v)
            parts{c} = ['"' strrep(v, '"', '''') '"'];
        elseif isempty(v) || (isscalar(v) && isnan(v))
            parts{c} = '';
        elseif isscalar(v) && v == round(v) && abs(v) < 1e9
            parts{c} = sprintf('%d', v);
        else
            parts{c} = sprintf('%.4g', v);
        end
    end
    fprintf(fid, '%s\n', strjoin(parts, ','));
end
fclose(fid);
end
