function draw_box(ax, x, y, w, h, str, size, face, edge, width, style, varargin)
%DRAW_BOX  Rounded box centred at (x,y) with a centred text; varargin: properties of the text.
if nargin < 10, width = 1.1; end
if nargin < 11, style = '-'; end
unit = get(ax, 'UserData'); r = 0.045;                               % corner radius (inches)
rectangle('Parent', ax, 'Position', [x - w/2, y - h/2, w, h], 'Curvature', min(2*r./([w h].*unit), 1), ...
          'FaceColor', face, 'EdgeColor', edge, 'LineWidth', width, 'LineStyle', style);
draw_text(ax, x, y, str, size, varargin{:});
end
