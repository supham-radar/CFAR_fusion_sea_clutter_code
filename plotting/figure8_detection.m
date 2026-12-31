function figure8_detection(d, folder)
%FIGURE8_DETECTION  Figure 8: detection probability of the three-node fusion on the test half, medians over the records.
%   (a) P_D predicted and measured against the SCNR, proposed design; (b) measured P_D of each scheme and NP upper bound
%   against the actual global P_FA.   d : contents of detection_curves.mat.
grey = [0.88 0.88 0.88]; fig = open_figure(3.39, 3.0); ax = data_axes(fig, [0.52 0.42 2.78 2.49], 8); set(ax, 'GridColor', grey, 'GridAlpha', 1);
color = [27 158 119; 230 159 0; 33 113 181]/255; marker = '^so'; levels = [1e-2 1e-3 1e-4]; items = {}; ns = numel(d.SCNR_dB);
for k = 1:3
    [~, a] = min(abs(log(d.alpha0/levels(k)))); name = sprintf('{\\it\\alpha}_0 = 10^{%d}, ', round(log10(levels(k))));
    line = {'LineStyle', '-', 'Color', color(k,:), 'LineWidth', 1.2};
    point = {'Marker', marker(k), 'Color', color(k,:), 'MarkerFaceColor', 'w', 'MarkerSize', 4, 'LineWidth', 0.9};
    plot(ax, d.SCNR_dB, reshape(median(d.PDm(:,a,:), 1), 1, ns), line{:});
    plot(ax, d.SCNR_dB, reshape(median(d.PDs(:,a,:), 1), 1, ns), point{:}, 'LineStyle', 'none');
    items = [items, {{[name 'predicted'], line}, {[name 'measured'], point}}]; %#ok<AGROW>
end
set(ax, 'XLim', [-0.7 30.7], 'YLim', [0 1.03], 'XTick', 0:5:30, 'YTick', 0:0.2:1);
xlabel(ax, 'SCNR (dB)'); ylabel(ax, '{\itP}_{D} (median over records)');
draw_legend(fig, items, 1, 1.80, 0, 1.33, 0.145, 7.3);
save_figure(fig, folder, 'Figure_8a');

fig = open_figure(3.39, 3.0); ax = data_axes(fig, [0.52 0.42 2.78 2.49], 8); set(ax, 'GridColor', grey, 'GridAlpha', 1);
x = d.P_FA(:).'; nx = numel(x); set(ax, 'XScale', 'log', 'XLim', [9e-5 1.1e-2], 'YLim', [0 0.8], 'XTick', [1e-4 1e-3 1e-2], 'YTick', 0:0.1:0.8);
[label, style] = scheme_styles(); label{1} = 'Independent'; label{4} = 'Direct counting'; items = cell(1, 5);
for m = 1:5
    y = reshape(median_finite(reshape(d.PDc(:,m,:), [], nx)), 1, nx); s = style{m}; i = 1:2:nx;
    plot(ax, x, y, s{:}, 'Marker', 'none'); plot(ax, x(i), y(i), s{:}, 'LineStyle', 'none'); items{m} = {label{m}, s};
end
bound = {'LineStyle', '-', 'Color', 'k', 'LineWidth', 0.8}; plot(ax, x, median(d.PDb, 1), bound{:});
xlabel(ax, 'actual global {\itP}_{FA}'); ylabel(ax, '{\itP}_{D} (median over records)');
draw_legend(fig, [items([5 1:4]), {{'NP upper bound', bound}}], 1, 0.62, 0, 2.81, 0.135, 7.3);
save_figure(fig, folder, 'Figure_8b');
end

function m = median_finite(X)
% Median of each column over the records in which the P_FA value is reached (all 21 in the paper)
m = zeros(1, size(X, 2)); for k = 1:size(X, 2), m(k) = median(X(isfinite(X(:,k)), k)); end
end
