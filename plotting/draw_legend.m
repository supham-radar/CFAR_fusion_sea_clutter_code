function draw_legend(fig, items, columns, x0, dx, y0, dy, size)
%DRAW_LEGEND  Legend drawn at fixed positions, identical in every MATLAB version.
%   items : cell {label, line/marker properties}, filled column by column in the given columns
%   x0, y0 : left end of the first sample and height of the first row (inches from the bottom left corner)
%   dx, dy : column positions relative to x0 (one value per column) and row spacing (inches)
p = get(fig, 'PaperSize'); ax = open_canvas(fig, [0 p(1)], [0 p(2)]);
n = numel(items); rows = ceil(n/columns);
for k = 1:n
    c = floor((k - 1)/rows); r = k - 1 - c*rows; x = x0 + dx(c + 1); y = y0 - r*dy;
    s = items{k}{2};
    if any(strcmp(s(1:2:end), 'LineStyle'))
        plot(ax, x + [-0.02 0.24], y*[1 1], s{:}, 'Marker', 'none');
        if any(strcmp(s(1:2:end), 'Marker')), plot(ax, x + 0.11, y, s{:}, 'LineStyle', 'none'); end
    else
        plot(ax, x + 0.11, y, s{:}, 'LineStyle', 'none');
    end
    draw_text(ax, x + 0.28, y, items{k}{1}, size, 'HorizontalAlignment', 'left');
end
end
