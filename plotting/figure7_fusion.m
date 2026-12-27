function figure7_fusion(d, alpha0, folder)
%FIGURE7_FUSION  Figure 7: detection probability of the three-node fusion on the test half.
%   (a) P_D predicted at the design stage and measured, proposed design, all records and levels alpha0;
%   (b) P_D difference between each scheme and the proposed one at the same actual global P_FA: median and
%   interquartile range over the records whose curves reach this P_FA (at least 5).
%   d : contents of fusion_design.mat (schemes: 1 independent, 2 Abraham + CA, 3 t copula, 4 counting, 5 proposed).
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

target = [3e-4 1e-3 3e-3 1e-2]; shift = linspace(-0.12, 0.12, 4); marker = 'sx^o';
color = [123 50 148; 192 57 43; 27 158 119; 230 159 0]/255; items = cell(1, 4);
label = {'Independent (estimated marginals)', 'Abraham + CA', '{\itt} copula', 'Direct counting (reference)'};
PD = pd_at_same_pfa(d.PFact, d.PDact, target);
fig = open_figure(3.39, 3.7); ax = data_axes(fig, [0.60 0.47 2.67 2.45], 8);
plot(ax, [-4 0], [0 0], 'k--', 'LineWidth', 0.8);
for m = 1:4
    s = {'Marker', marker(m), 'Color', color(m,:), 'MarkerFaceColor', 'w', 'MarkerSize', 4.5, 'LineWidth', 0.9};
    for t = 1:numel(target)
        v = PD(:,m,t) - PD(:,proposed,t); v = v(isfinite(v)); if numel(v) < 5, continue; end
        q = quantile_linear(v, [0.25 0.5 0.75]); x = log10(target(t)) + shift(m);
        plot(ax, [x x], q([1 3]), 'Color', color(m,:), 'LineWidth', 0.9);
        for e = q([1 3]), plot(ax, x + [-0.025 0.025], [e e], 'Color', color(m,:), 'LineWidth', 0.9); end
        plot(ax, x, q(2), s{:});
    end
    items{m} = {label{m}, s};
end
set(ax, 'XLim', [-3.72 -1.8], 'XTick', log10(target), 'XTickLabel', {'3\times10^{-4}', '10^{-3}', '3\times10^{-3}', '10^{-2}'});
xlabel(ax, 'actual global {\itP}_{FA}'); ylabel(ax, ['{\itP}_{D}(scheme) ' char(8211) ' {\itP}_{D}(proposed)']);
draw_legend(fig, items, 1, 0.75, 0, 3.58, 0.16, 7.3);
save_figure(fig, folder, 'Figure_7b');
end

function out = pd_at_same_pfa(pfa, pd, target)
% P_D interpolated in log10(P_FA) at the target values: [record x scheme x target], NaN outside the curve
[nr, ns, ~] = size(pfa); out = nan(nr, ns, numel(target));
for r = 1:nr
    for m = 1:ns
        [x, order] = sort(reshape(pfa(r,m,:), 1, [])); y = reshape(pd(r,m,:), 1, []); y = y(order);
        if any(~isfinite(x)) || any(diff(x) == 0), continue; end
        ok = target >= x(1) & target <= x(end);
        if any(ok), out(r,m,ok) = interp1(log10(x), y, log10(target(ok))); end
    end
end
end
