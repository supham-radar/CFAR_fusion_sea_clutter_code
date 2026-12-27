function figure3_netrad_geometry(folder)
%FIGURE3_NETRAD_GEOMETRY  Figure 3: geometry of the NetRAD network (x along the baseline, y towards the sea).
blue = [31 95 191]/255; orange = [217 95 2]/255; sea = [227 239 249]/255; dark = [0.13 0.13 0.13];
s = 0.72; xl = [-0.77 2.57]; yl = [-2.02 2.72];                       % inches per drawing unit, limits
fig = open_figure(diff(xl)*s, diff(yl)*s); ax = open_canvas(fig, xl, yl);
patch([-0.75 2.55 2.55 -0.75], [0.35 0.35 2.70 2.70], sea, 'Parent', ax, 'EdgeColor', 'none');
x = linspace(-0.75, 2.55, 300);
for y0 = 0.55:0.32:2.45, plot(ax, x, y0 + 0.035*sin(2*pi*x/0.42 + 3*y0), 'Color', [169 203 232]/255, 'LineWidth', 0.5); end
plot(ax, [-0.75 2.55], [0.35 0.35], 'k', 'LineWidth', 0.9);
draw_text(ax, -0.65, 2.59, 'sea surface', 7.6, 'Color', [31 79 122]/255, 'HorizontalAlignment', 'left');

n3 = [0 0]; n12 = [1.8 0]; P = [0.9 1.75];                            % nodes and test cell
node(n3, 'N3', {'Tx + Rx', '(monostatic)'}, orange);
node(n12, 'N1, N2', {'Rx only, H and V', '(bistatic)'}, [1 1 1]);

% common range cells along the N3 beam, test cell in red
u = (P - n3)/norm(P - n3); v = [-u(2) u(1)]; t = linspace(0, 2*pi, 100).';
E = P + 0.31*cos(t)*u + 0.17*sin(t)*v; patch(E(:,1), E(:,2), [1 1 1], 'Parent', ax, 'EdgeColor', dark, 'LineWidth', 0.6);
for j = -3:3
    c = P + 0.085*j*u; X = [c-0.04*u-0.12*v; c+0.04*u-0.12*v; c+0.04*u+0.12*v; c-0.04*u+0.12*v];
    if j == 0, color = [178 24 43]/255; else, color = [1 1 1]; end
    patch(X(:,1), X(:,2), color, 'Parent', ax, 'EdgeColor', [0.33 0.33 0.33], 'LineWidth', 0.35);
end

% propagation paths, bistatic angle, baseline
draw_arrow(ax, n3 + 0.2*u, P - 0.32*u, orange, 0.9, '-', true);
w = (n12 - P)/norm(n12 - P); draw_arrow(ax, P + 0.2*w, n12 + [0 0.18], blue, 0.9, '--');
a = linspace(atan2(-u(2), -u(1)), atan2(w(2), w(1)), 40); plot(ax, P(1) + 0.45*cos(a), P(2) + 0.45*sin(a), 'Color', dark, 'LineWidth', 0.6);
draw_text(ax, P(1), P(2) - 0.60, '\theta_{\itB}', 9.5);
draw_arrow(ax, [0.22 0], [1.58 0], [0.33 0.33 0.33], 0.5, '-', true);
draw_text(ax, 0.9, 0.12, 'baseline', 7.8);

% links to the fusion centre
draw_box(ax, 0.9, -1.74, 1.1, 0.46, {'Fusion', 'centre'}, 8.5, [232 240 251]/255, dark, 0.8);
plot(ax, [0 0.585], [-0.92 -1.5], ':', 'Color', orange, 'LineWidth', 0.9); draw_text(ax, 0.10, -1.24, '{\itU}_3', 8.1, 'Color', orange);
plot(ax, [1.8 1.215], [-0.92 -1.5], ':', 'Color', blue, 'LineWidth', 0.9); draw_text(ax, 1.80, -1.24, '{\itU}_1, {\itU}_2', 8.1, 'Color', blue);
save_figure(fig, folder, 'Figure_3');
    function node(p, name, note, color)
        patch(p(1) + [-0.13 0.13 0], p(2) + [-0.10 -0.10 0.16], color, 'Parent', ax, 'EdgeColor', dark, 'LineWidth', 0.6);
        draw_text(ax, p(1), p(2) - 0.27, name, 9.5, 'FontWeight', 'bold');
        draw_text(ax, p(1), p(2) - 0.60, note, 7.8);
    end
end
