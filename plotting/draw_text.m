function draw_text(ax, x, y, str, size, varargin)
%DRAW_TEXT  Text in Arial, centred at (x,y) by default; varargin: any property of TEXT.
%   A string that contains '$' is LaTeX, otherwise TeX. A cell array gives several lines around y.
if ~iscell(str), str = {str}; end
unit = get(ax, 'UserData'); pitch = 1.25*size/72/unit(2); n = numel(str);
for k = 1:n
    if any(str{k} == '$'), interp = 'latex'; else, interp = 'tex'; end
    text(x, y + ((n + 1)/2 - k)*pitch, str{k}, 'Parent', ax, 'FontName', 'Arial', 'FontSize', size, ...
         'Interpreter', interp, 'HorizontalAlignment', 'center', 'VerticalAlignment', 'middle', varargin{:});
end
end
