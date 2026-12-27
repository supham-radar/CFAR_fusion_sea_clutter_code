function figure2_dependence_model(folder)
%FIGURE2_DEPENDENCE_MODEL  Figure 2: proposed dependence model, within a node and between nodes.
blue = [33 102 172]/255; red = [178 24 43]/255; fill = [222 235 247]/255; grey = [0.97 0.97 0.97];
pale = [232 238 247]/255; sand = [253 233 196]/255; k = [0 0 0]; fs = 9; fss = 8;
s = 0.29; xl = [-0.9 27.2]; yl = [0.4 10.9];                          % inches per drawing unit, limits
fig = open_figure(diff(xl)*s, diff(yl)*s); ax = open_canvas(fig, xl, yl);
R = 0.65; xe = 1.6; xg = 6.4; xt = 11.2; xc = 15.7; xf = 20.0; xj = 24.6; rows = [7.0 3.2]; ym = mean(rows);
titles = {xe, 'white innovations'; xg, 'latent Gaussian field'; xt, 'texture'; xc, 'clutter'; xf, 'local CFAR'; xj, 'fusion centre'};
for j = 1:size(titles, 1), draw_text(ax, titles{j,1}, 10.4, titles{j,2}, fss, 'FontAngle', 'italic'); end
plot(ax, [xe-R xg+R], [9.1 9.1], 'Color', blue, 'LineWidth', 0.8);
draw_text(ax, (xe+xg)/2, 9.45, 'within node: range correlation {\itr}_{\iti}({\itd})', fss, 'Color', blue);
for j = 1:2
    y = rows(j); q = char('i' + j - 1); sub = ['_{\it' q '}'];
    circle(xe, y, ['{\boldmath$\varepsilon$}$_' q '$']);
    circle(xg, y, ['$\mathbf{g}_' q '$']);
    circle(xt, y, ['{\boldmath$\tau$}$_' q '$']);
    draw_arrow(ax, [xe+R y], [xg-R y]);
    draw_text(ax, (xe+xg)/2, y+0.5, ['\times {\bfS}' sub], fs);
    draw_text(ax, (xe+xg)/2, y-0.5, ['{\bfS}' sub ' = {\bfR}' sub '^{1/2}'], fss);
    draw_arrow(ax, [xg+R y], [xt-R y]);
    draw_text(ax, (xg+xt)/2, y+0.5, ['{\itF}' sub '^{-1}[\Phi(\cdot)]'], fs);
    draw_text(ax, (xg+xt)/2, y-0.7, {'any marginal', 'distribution'}, fss);
    draw_arrow(ax, [xt+R y], [xc-1.5 y]);
    draw_box(ax, xc, y, 3.0, 1.4, {['$x_' q '(k)=$'], ['$\sqrt{\beta_' q '(k)}\,w_' q '(k)$']}, fs, grey, blue);
    draw_arrow(ax, [xc y-1.5], [xc y-0.7]);
    draw_text(ax, xc+0.45, y-1.15, ['{\bfw}' sub], fs);
    draw_arrow(ax, [xc+1.5 y], [xf-1.3 y]);
    draw_box(ax, xf, y, 2.6, 1.4, {['$P_{h,' q '}(${\boldmath$\tau$}$_' q ')$'], '(Lemma 1)'}, fs, sand, blue);
    draw_arrow(ax, [xf+1.3 y], [xj-2.2 y]);
    draw_text(ax, 21.85, y+0.45, ['{\itU}' sub], fs+1, 'Color', blue);
end
top = rows(1)-R-0.05; low = rows(2)+R+0.05; left = {'Color', red, 'HorizontalAlignment', 'left'};
draw_arrow(ax, [xe low], [xe top], red, 1.4, '-', true);
draw_text(ax, xe-0.65, ym, '{\itc}''_{\itij}', fs+1, 'Color', red);
draw_text(ax, xe+0.2, ym, {'same cell', 'only'}, fss, left{:});
draw_arrow(ax, [xg low], [xg top], red, 1.4, '-', true);
draw_text(ax, xg+0.2, ym, {'{\itc}_{\itij} at the', 'test cell'}, fss, left{:});
draw_arrow(ax, [xt low], [xt top], red, 1.0, '--', true);
draw_text(ax, xt+0.2, ym, {'dependent', 'textures'}, fss, left{:});
draw_text(ax, xc, ym-0.3, {'independent', 'speckle', '(Assumption 1)'}, fss);
for x = [xe xg xt xf], draw_dots(ax, x, 1.1, [0 1]); end
draw_box(ax, xj, ym, 4.4, 5.2, {'joint', 'decisions', '{\itm}_{\ith}({\bfu})', '(Lemma 2)', ' ', '\rightarrow NP fusion'}, fs, pale, k);
save_figure(fig, folder, 'Figure_2');
    function circle(x, y, str)
        rectangle('Parent', ax, 'Position', [x-R y-R 2*R 2*R], 'Curvature', [1 1], 'FaceColor', fill, 'EdgeColor', blue, 'LineWidth', 1.2);
        draw_text(ax, x, y, str, 11);
    end
end
