function figure5_correlation_length(d, folder)
%FIGURE5_CORRELATION_LENGTH  Figure 5: effect of the texture correlation length L on two identical nodes.
%   (a) actual / nominal local P_FA; (b), (c) 1+kappa_12 with the nominal and the oracle threshold, with
%   the upper bound as dashed lines. d : contents of figure5_curves.mat.
color = [26 152 80; 215 48 39; 33 102 172; 118 42 131; 0 0 0; 224 130 20]/255;    % L = 1, 2, 4, 8, 16, inf
marker = 'os^vdp'; filled = [false true false true false true];
n = numel(d.L); style = cell(1, n); items = cell(1, n+1);
for i = 1:n
    face = [1 1 1]; if filled(i), face = color(i,:); end
    line = '-'; name = sprintf('{\\itL} = %g', d.L(i));
    if isinf(d.L(i)), line = ':'; name = '{\itr}({\itd}) \equiv 1'; end
    style{i} = {'Color', color(i,:), 'LineStyle', line, 'LineWidth', 1, 'Marker', marker(i), 'MarkerSize', 3.6, 'MarkerFaceColor', face};
    items{i} = {name, style{i}};
end
items{n+1} = {'Gebelein bound (b, c)', {'Color', 'k', 'LineStyle', '--', 'LineWidth', 0.7}};
fig = open_figure(3.4, 7.2);
draw_legend(fig, items([1 5 2 6 3 7 4]), 4, 0.12, [0 0.72 1.52 2.55], 7.08, 0.16, 7.5);
key = {'pf', 'kn', 'ko'}; bound = {'', 'bound_n', 'bound_o'}; tag = {'(a)', '(b)', '(c)'};
ylab = {'actual / nominal local {\itP}_{FA}', '1 + \kappa_{12}', '1 + \kappa_{12}'};
ylim = {[1 1e4], [0.7 30], [0.7 3e3]};                               % vertical limits of the panels
xlab = {'nominal local {\itP}_{FA}', 'nominal local {\itP}_{FA}', 'local {\itP}_{FA} (oracle)'};
for j = 1:3
    ax = data_axes(fig, [0.55 0.45 + (3-j)*2.22 2.77 1.72], 8);
    for i = 1:n
        plot(ax, d.p, d.(key{j})(i,:), style{i}{:});
        if j > 1 && ~isinf(d.L(i)), plot(ax, d.p, d.(bound{j})(i,:), '--', 'Color', color(i,:), 'LineWidth', 0.7); end
    end
    set(ax, 'XScale', 'log', 'YScale', 'log', 'XDir', 'reverse', 'XLim', [min(d.p)/1.3 max(d.p)*1.3], 'XTick', 10.^(-5:-2), 'YLim', ylim{j}, 'YTick', 10.^(0:4));
    xlabel(ax, xlab{j}); ylabel(ax, ylab{j});
    text(0.03, 0.92, tag{j}, 'Parent', ax, 'Units', 'normalized', 'FontName', 'Arial', 'FontSize', 8);
end
save_figure(fig, folder, 'Figure_5');
end
