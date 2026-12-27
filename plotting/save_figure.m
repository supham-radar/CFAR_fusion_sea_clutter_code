function save_figure(fig, folder, name)
%SAVE_FIGURE  Write <name>.pdf (vector, used in the paper) and <name>.png (300 dpi, preview); close the figure.
if ~exist(folder, 'dir'), mkdir(folder); end
print(fig, fullfile(folder, [name '.pdf']), '-dpdf', '-painters');
print(fig, fullfile(folder, [name '.png']), '-dpng', '-r300');
close(fig);
fprintf('  %s.pdf\n', name);
end
