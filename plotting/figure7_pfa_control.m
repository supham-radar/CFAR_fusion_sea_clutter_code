function figure7_pfa_control(d, folder)
%FIGURE7_PFA_CONTROL  Figure 7: actual global P_FA of each scheme on the test half, divided by the design level alpha0.
%   Lines: median over the records; band: interquartile range of the proposed design (values of Table 6).
%   d : contents of fusion_design.mat (schemes: 1 independent, 2 Abraham + CA, 3 t copula, 4 counting, 5 proposed).
a = d.alpha0(:).'; ratio = d.PFact ./ reshape(a, 1, 1, []); na = numel(a); band = [0.84 0.90 0.95]; q = zeros(2, na);
for k = 1:na, q(:,k) = quantile_linear(ratio(:,5,k), [0.25 0.75]); end
fig = open_figure(3.39, 2.47); ax = data_axes(fig, [0.52 0.42 2.78 1.49], 8);
set(ax, 'XScale', 'log', 'YScale', 'log', 'XLim', [8e-5 1.25e-2], 'YLim', [0.3 6], 'XTick', a, 'YTick', [0.5 1 2 5], ...
    'XTickLabel', {'10^{-4}', '3.16\times10^{-4}', '10^{-3}', '3.16\times10^{-3}', '10^{-2}'}, 'YTickLabel', {'0.5', '1', '2', '5'}, ...
    'XMinorTick', 'off', 'YMinorTick', 'off');
patch([a fliplr(a)], [q(1,:) fliplr(q(2,:))], band, 'EdgeColor', 'none', 'Parent', ax);
level = {'LineStyle', '--', 'Color', 'k', 'LineWidth', 0.8}; plot(ax, [8e-5 1.25e-2], [1 1], level{:});
[label, style] = scheme_styles(); items = cell(1, 5);
for m = [1:4 5]
    plot(ax, a, reshape(median(ratio(:,m,:), 1), 1, na), style{m}{:}); items{m} = {label{m}, style{m}};
end
xlabel(ax, 'design level {\it\alpha}_0'); ylabel(ax, 'actual global {\itP}_{FA} / {\it\alpha}_0 (median)');
items = [items([5 1 2]), {{'design level', level}}, items([3 4]), {{'IQR, proposed', {'LineStyle', '-', 'Color', band, 'LineWidth', 5}}}];
draw_legend(fig, items, 2, 0.06, [0 1.80], 2.37, 0.125, 6.8);
save_figure(fig, folder, 'Figure_7');
end
