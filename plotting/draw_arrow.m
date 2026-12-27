function draw_arrow(ax, p, q, color, width, style, both)
%DRAW_ARROW  Arrow from p to q with a filled head at q (and at p when both = true).
if nargin < 4, color = [0 0 0]; end
if nargin < 5, width = 1.1; end
if nargin < 6, style = '-'; end
if nargin < 7, both = false; end
unit = get(ax, 'UserData'); len = 0.075; half = 0.030;                % head size (inches)
a = p.*unit; b = q.*unit; u = (b - a)/norm(b - a); v = [-u(2) u(1)];
a0 = a; if both, a0 = a + 0.8*len*u; end
b0 = b - 0.8*len*u;
plot(ax, [a0(1) b0(1)]/unit(1), [a0(2) b0(2)]/unit(2), 'Color', color, 'LineWidth', width, 'LineStyle', style);
head(b, u);
if both, head(a, -u); end
    function head(tip, d)
        X = [tip; tip - len*d + half*v; tip - len*d - half*v];
        patch(X(:,1)/unit(1), X(:,2)/unit(2), color, 'Parent', ax, 'EdgeColor', 'none');
    end
end
