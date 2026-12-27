function ax = open_canvas(fig, xl, yl)
%OPEN_CANVAS  Invisible axes covering the whole figure, for drawings and legends.
%   xl, yl : limits of the drawing coordinates. ax.UserData = inches per unit in x and y, used by the
%   draw_* functions to keep arrow heads, corners and line spacing in physical size.
p = get(fig, 'PaperSize');
ax = axes('Parent', fig, 'Units', 'normalized', 'Position', [0 0 1 1], 'XLim', xl, 'YLim', yl, ...
          'Visible', 'off', 'UserData', p ./ [diff(xl) diff(yl)]);
hold(ax, 'on');
end
