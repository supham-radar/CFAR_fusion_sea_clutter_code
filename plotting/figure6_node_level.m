function figure6_node_level(d, folder)
%FIGURE6_NODE_LEVEL  Figure 6: predicted against measured values at the node level (CA-CFAR).
%   (a) local P_FA / nominal; (b) 1+kappa_ij with the nominal threshold. Horizontal bars: 95% confidence
%   interval of the measurement. d : contents of node_prediction_CA.mat.
nodes = [8 81 156; 217 95 2; 27 158 119]/255; pairs = [192 57 43; 150 150 150; 150 150 150]/255; en = char(8211);
q = 'local {\itP}_{FA} / nominal'; kappa = '1 + \kappa_{\itij}';
panel(folder, 'Figure_6a', d.PFm, d.PFp, d.PFlo, d.PFhi, nodes, {'N1', 'N2', 'N3'}, [1 200], q);
panel(folder, 'Figure_6b', 1+d.KNm, 1+d.KNp, 1+d.KNlo, 1+d.KNhi, pairs, {['N1' en 'N2'], ['N1' en 'N3'], ['N2' en 'N3']}, [0.5 30], kappa);
end

function panel(folder, name, m, p, lo, hi, color, label, lim, quantity)
% Arrays [record x node or pair x level]; level 1 = 1e-2 (open markers), level 2 = 1e-3 (filled markers)
marker = 'os^'; grey = [0.6 0.6 0.6]; fig = open_figure(3.39, 3.45);
ax = data_axes(fig, [0.52 0.47 2.52 2.52], 8);
set(ax, 'XScale', 'log', 'YScale', 'log', 'XLim', lim, 'YLim', lim);
for ip = 1:2
    for j = 1:3
        lohi = [min(lo(:,j,ip), m(:,j,ip)), max(hi(:,j,ip), m(:,j,ip))]; lohi = max(lohi, lim(1)/10);
        for r = 1:size(m, 1), plot(ax, lohi(r,:), p(r,j,ip)*[1 1], 'Color', grey, 'LineWidth', 0.5); end
    end
end
plot(ax, lim, lim, 'k-', 'LineWidth', 0.7); plot(ax, lim, 2*lim, 'k:', 'LineWidth', 0.6); plot(ax, lim, lim/2, 'k:', 'LineWidth', 0.6);
for ip = 1:2
    for j = 1:3
        if ip == 1, face = [1 1 1]; else, face = color(j,:); end
        plot(ax, m(:,j,ip), p(:,j,ip), marker(j), 'Color', color(j,:), 'MarkerFaceColor', face, 'MarkerSize', 3.6, 'LineWidth', 0.7);
    end
end
xlabel(ax, ['measured ' quantity]); ylabel(ax, ['predicted ' quantity]);
items = cell(1, 3);
for j = 1:3, items{j} = {label{j}, {'Marker', marker(j), 'Color', color(j,:), 'MarkerFaceColor', color(j,:), 'MarkerSize', 3.6}}; end
draw_legend(fig, items, 1, 0.60, 0, 2.88, 0.15, 7.3);
dot = {'Marker', 'o', 'Color', 'k', 'MarkerSize', 3.6, 'MarkerFaceColor'};
items = {{'{\itp} = 10^{-2} (open)', [dot {[1 1 1]}]}, {'{\itp} = 10^{-3} (filled)', [dot {[0 0 0]}]}, ...
         {'exact', {'Color', 'k', 'LineStyle', '-', 'LineWidth', 0.7}}, {'factor 2', {'Color', 'k', 'LineStyle', ':', 'LineWidth', 0.7}}, ...
         {'95% CI', {'Color', grey, 'LineStyle', '-', 'LineWidth', 0.6}}};
draw_legend(fig, items, 3, 0.30, [0 1.35 2.2], 3.34, 0.16, 7.3);
save_figure(fig, folder, name);
end
