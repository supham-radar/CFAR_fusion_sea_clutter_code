function figure4_processing_chain(folder)
%FIGURE4_PROCESSING_CHAIN  Figure 4: processing chain, steps 1-9, for estimation, design and evaluation.
grey = [217 217 217]/255; light = [207 226 243]/255; sand = [253 233 196]/255; white = [1 1 1]; k = [0 0 0]; fs = 9;
fig = open_figure(5.0, 3.95); ax = open_canvas(fig, [2 101], [10 100]);
draw_box(ax, 50, 94.5, 50, 8, 'NetRAD data (21 records)', fs, grey, k, 0.9, '-', 'FontWeight', 'bold');
draw_arrow(ax, [50 90.5], [50 86.5], k, 0.9);
draw_box(ax, 50, 82.5, 92, 8, '(1) Pre-processing', fs, grey, k, 0.9);
draw_arrow(ax, [22 78.5], [22 73.5], k, 0.9);      draw_text(ax, 23.5, 76.3, 'fit half', fs-0.5, 'HorizontalAlignment', 'left');
draw_arrow(ax, [77 78.5], [77 67], k, 0.9, '--');  draw_text(ax, 78.5, 73, 'test half', fs-0.5, 'HorizontalAlignment', 'left');
y = [69.5 56.5 43.5 30.5 17.5];
label = {'(2) Texture estimate', '(3) Empirical marginal', '(4) Speckle correlation', '(5) Range correlation', '(6) Coupling {\itc}_{\itij}'};
for j = 1:5
    draw_box(ax, 22, y(j), 36, 8, label{j}, fs, light, k, 0.9);
    if j < 5, draw_arrow(ax, [22 y(j)-4], [22 y(j+1)+4], k, 0.9); end
end
draw_box(ax, 77, 62, 38, 10, {'(9) Fusion test', '({\itP}_{FA}, {\itP}_{D} on test half)'}, fs, white, k, 0.9, '--');
draw_box(ax, 77, 47, 38, 10, {'Node-level test, whole record', '$(\hat{p}_i/p,\ 1+\hat{\kappa}_{ij})$'}, fs, white, k, 0.9, ':');
draw_box(ax, 77, 32, 38, 10, {'(7) Decision probabilities', '(Monte Carlo, Lemma 1)'}, fs, sand, k, 0.9);
draw_box(ax, 77, 15.5, 38, 8, '(8) NP fusion design', fs, sand, k, 0.9);
draw_arrow(ax, [40 17.5], [58 32], k, 0.9);
draw_arrow(ax, [77 37], [77 42], k, 0.9, ':');
draw_arrow(ax, [77 27], [77 19.5], k, 0.9);
plot(ax, [96 99 99], [15.5 15.5 62], 'k', 'LineWidth', 0.9); draw_arrow(ax, [99.1 62], [96 62], k, 0.9);
save_figure(fig, folder, 'Figure_4');
end
