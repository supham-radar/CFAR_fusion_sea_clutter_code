function fig = open_figure(width, height)
%OPEN_FIGURE  White figure of the given size in inches; the exported PDF has exactly this size.
fig = figure('Visible', 'off', 'Color', 'w', 'Units', 'inches', 'Position', [1 1 width height], ...
             'PaperUnits', 'inches', 'PaperSize', [width height], 'PaperPosition', [0 0 width height]);
end
