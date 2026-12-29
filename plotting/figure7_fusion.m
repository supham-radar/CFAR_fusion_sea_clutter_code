function figure7_fusion(d, b, alpha0, folder)
%FIGURE7_FUSION  Figure 7: detection probability of the three-node fusion on the test half.
%   (a) P_D predicted at the design stage and measured, proposed design, all records and levels alpha0;
%   (b) measured P_D of each scheme minus the NP upper bound at the same actual global P_FA: median and
%   interquartile range over the records.
%   d : contents of fusion_design.mat (schemes: 1 independent, 2 Abraham + CA, 3 t copula, 4 counting, 5 proposed).
%   b : contents of np_bound.mat (step 7).
proposed = 5; levels = {'10^{-4}', '3.16\times10^{-4}', '10^{-3}', '3.16\times10^{-3}', '10^{-2}'};
color = [8 48 107; 33 113 181; 107 174 214; 217 95 2; 253 174 107]/255; marker = 'osd^v'; items = cell(1, 5);
fig = open_figure(3.39, 3.7); ax = data_axes(fig, [0.52 0.47 2.52 2.52], 8);
plot(ax, [0 1], [0 1], 'k-', 'LineWidth', 0.8);
for t = 1:numel(alpha0)
    s = {'Marker', marker(t), 'Color', color(t,:), 'MarkerFaceColor', 'w', 'MarkerSize', 3.8, 'LineWidth', 0.8};
    plot(ax, d.PDdes(:,proposed,t), d.PDact(:,proposed,t), s{:}, 'LineStyle', 'none');
    items{t} = {['\alpha_0 = ' levels{t}], s};
end
set(ax, 'XLim', [0.1 0.9], 'YLim', [0.1 0.9], 'XTick', 0.1:0.2:0.9, 'YTick', 0.1:0.2:0.9);
xlabel(ax, 'predicted {\itP}_{D} (design)'); ylabel(ax, 'measured {\itP}_{D} (test half)');
draw_legend(fig, items, 2, 0.45, [0 1.40], 3.58, 0.17, 7.3);
save_figure(fig, folder, 'Figure_7a');

gap = b.PDact - b.PDbound; na = numel(alpha0); shift = linspace(-0.33, 0.33, 5); marker = 'sx^od';
color = [123 50 148; 192 57 43; 27 158 119; 230 159 0; 33 113 181]/255; items = cell(1, 5);
label = {'Independent (estimated marginals)', 'Abraham + CA', '{\itt} copula', 'Direct counting (reference)', 'Proposed'};
fig = open_figure(3.39, 3.7); ax = data_axes(fig, [0.60 0.47 2.67 2.23], 8); set(ax, 'XGrid', 'off');
for k = 1:na-1, plot(ax, k + [0.5 0.5], [-0.37 0.02], 'Color', [0.75 0.75 0.75], 'LineWidth', 0.5); end
plot(ax, [0.5 na+0.5], [0 0], 'k--', 'LineWidth', 0.8);
for m = 1:5
    face = 'w'; if m == proposed, face = color(m,:); end
    s = {'Marker', marker(m), 'Color', color(m,:), 'MarkerFaceColor', face, 'MarkerSize', 4.5, 'LineWidth', 0.9};
    for t = 1:na
        q = quantile_linear(gap(:,m,t), [0.25 0.5 0.75]); x = t + shift(m);
        plot(ax, [x x], q([1 3]), 'Color', color(m,:), 'LineWidth', 0.9);
        for e = q([1 3]), plot(ax, x + [-0.045 0.045], [e e], 'Color', color(m,:), 'LineWidth', 0.9); end
        plot(ax, x, q(2), s{:});
    end
    items{m} = {label{m}, s};
end
items = [items([5 1:4]), {{'NP upper bound', {'LineStyle', '--', 'Color', 'k', 'LineWidth', 0.8}}}];
set(ax, 'XLim', [0.5 na+0.5], 'XTick', 1:na, 'XTickLabel', {'10^{-4}', '3.16\times10^{-4}', '10^{-3}', '3.16\times10^{-3}', '10^{-2}'}, ...
    'YLim', [-0.37 0.02], 'YTick', -0.35:0.05:0, ...
    'YTickLabel', {'-0.35', '-0.30', '-0.25', '-0.20', '-0.15', '-0.10', '-0.05', '0'});
xlabel(ax, 'design level {\it\alpha}_0'); ylabel(ax, ['{\itP}_{D} ' char(8211) ' NP upper bound at the same actual {\itP}_{FA}']);
draw_legend(fig, items, 1, 0.75, 0, 3.61, 0.145, 7.3);
save_figure(fig, folder, 'Figure_7b');
end
