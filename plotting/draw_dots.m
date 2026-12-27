function draw_dots(ax, x, y, direction)
%DRAW_DOTS  Three dots centred at (x,y); direction = [1 0] horizontal, [0 1] vertical.
unit = get(ax, 'UserData'); d = (-1:1).'*0.075;
plot(ax, x + d*direction(1)/unit(1), y + d*direction(2)/unit(2), 'ko', 'MarkerSize', 2, 'MarkerFaceColor', 'k');
end
