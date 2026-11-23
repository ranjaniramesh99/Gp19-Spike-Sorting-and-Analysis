function save_figure(fig, fileName, O)
% SAVE_FIGURE  Save a figure as PNG (works in MATLAB and Octave).
if ~O.saveFigs
    return;
end
folder = fileparts(fileName);
if ~isempty(folder) && ~exist(folder, 'dir'), mkdir(folder); end
set(fig, 'PaperPositionMode', 'auto');
print(fig, fileName, '-dpng', sprintf('-r%d', O.figRes));
if O.closeFigs, close(fig); end
end
