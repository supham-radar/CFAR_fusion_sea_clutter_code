function figure1_system(folder)
%FIGURE1_SYSTEM  Figure 1: distributed CFAR system. (a) architecture; (b) processing chain of each receiver.
blue = [33 102 172]/255; red = [178 24 43]/255; light = [198 219 239]/255; dark = [0.3 0.3 0.3];
grey = [0.97 0.97 0.97]; pale = [232 238 247]/255; sand = [253 233 196]/255; k = [0 0 0]; fs = 8;
s = 0.25;                                                             % inches per drawing unit
fig = open_figure(27.3*s, 12*s); ax = open_canvas(fig, [-0.2 27.1], [-0.1 11.9]);

% --- (a) architecture ---
draw_text(ax, 0, 11.5, '(a)', fs+2, 'FontWeight', 'bold', 'HorizontalAlignment', 'left');
c = [5 7.4]; w = 0.46; n_ref = 4; n_guard = 1; L = (n_ref + n_guard + 0.5)*w/sqrt(2);
for side = [-1 1]
    plot(ax, [5+side*3.5, c(1)+side*L], [3.95, c(2)-L], 'Color', blue, 'LineWidth', 1.2);
    plot(ax, c(1)+side*(L+[0 0.57]), c(2)+L+[0 0.57], 'Color', blue, 'LineWidth', 1.2);
end
for u = [1 -1; 1 1]/sqrt(2)                                           % the two receiver beams
    for j = [-(n_ref+n_guard):-1, 1:n_ref+n_guard]
        if abs(j) <= n_guard, range_cell(ax, c + j*w*u.', u.', w, [1 1 1], 1);
        else,                 range_cell(ax, c + j*w*u.', u.', w, light, 0); end
    end
end
range_cell(ax, c, [1 1]/sqrt(2), w, red, 2);
d = w/sqrt(2);
draw_text(ax, 0, 7.9, 'Test cell', fs, 'HorizontalAlignment', 'left');
draw_arrow(ax, [2.15 7.75], [4.65 7.45], k, 0.7);
draw_text(ax, 5, 4.95, 'Guard cells', fs);
draw_arrow(ax, [4.75 5.25], c + [-d -d] + [0.03 -0.2], k, 0.7);
draw_arrow(ax, [5.25 5.25], c + [d -d] + [-0.03 -0.2], k, 0.7);
draw_text(ax, 8.05, 7.45, {'Reference', 'cells'}, fs, 'HorizontalAlignment', 'left');
draw_arrow(ax, [7.95 7.8], c + 4*d*[1 1] + [0.2 -0.15], k, 0.7);
draw_arrow(ax, [7.95 7.1], c + 4*d*[1 -1] + [0.2 0.15], k, 0.7);
patch(5 + [-0.28 0.28 0], 11.1 + [0.45 0.45 -0.05], dark, 'Parent', ax);
plot(ax, [5 5], [11.05 10.8], 'k', 'LineWidth', 1);
for r = [0.25 0.42]
    t = linspace(1.2*pi, 1.8*pi, 30); plot(ax, 5 + r*cos(t), 10.8 + 0.6*r*sin(t), 'k', 'LineWidth', 0.7);
end
draw_text(ax, 5.45, 11.3, 'Transmitter', fs, 'HorizontalAlignment', 'left');
draw_arrow(ax, [5 10.45], [5 7.85], dark, 1.1, '-.');
draw_box(ax, 1.5, 3.5, 2.9, 0.9, 'Receiver 1', fs, grey, blue);
draw_box(ax, 8.5, 3.5, 2.9, 0.9, 'Receiver {\itN}', fs, grey, blue);
draw_dots(ax, 5, 3.5, [1 0]);
draw_box(ax, 5, 1.2, 3.5, 0.9, 'Fusion centre', fs, pale, k);
draw_arrow(ax, [1.5 3.05], [4.4 1.65], blue); draw_text(ax, 2.35, 2.1, '{\itU}_1', fs+1, 'Color', blue);
draw_arrow(ax, [8.5 3.05], [5.6 1.65], blue); draw_text(ax, 7.65, 2.1, '{\itU}_{\itN}', fs+1, 'Color', blue);
draw_arrow(ax, [5 0.75], [5 0], k); draw_text(ax, 5.55, 0.3, '{\itU}_0', fs+1);

% --- (b) processing chain ---
x0 = 10.6; draw_text(ax, x0, 11.5, '(b)', fs+2, 'FontWeight', 'bold', 'HorizontalAlignment', 'left');
rows = [9.6 6.2 1.9]; idx = {'1', '2', '{\itN}'}; into = [7.5 6.2 4.9];
for j = 1:3
    y = rows(j);
    plot(ax, x0 + [0.35 0.35], y + [0 0.55], 'k', 'LineWidth', 1);
    plot(ax, x0 + [0.12 0.35 0.58], y + [0.85 0.55 0.85], 'k', 'LineWidth', 1);
    draw_arrow(ax, [x0+0.35 y], [x0+1 y]);
    draw_box(ax, x0+2.15, y, 2.3, 1.15, {'Matched', 'filter'}, fs, grey, blue);
    draw_arrow(ax, [x0+3.3 y], [x0+4.8 y]);
    draw_text(ax, x0+4, y+0.5, ['{\itx}_{' idx{j} '}({\itk})'], fs);
    draw_box(ax, x0+6.2, y, 2.8, 1.15, {'Square-law', 'detector'}, fs, grey, blue);
    draw_arrow(ax, [x0+7.6 y], [x0+9.1 y]);
    draw_text(ax, x0+8.3, y+0.5, ['{\itz}_{' idx{j} '}({\itk})'], fs);
    draw_box(ax, x0+9.95, y, 1.7, 1.15, 'CFAR', fs, sand, blue);
    draw_arrow(ax, [x0+9.95 y-1.35], [x0+9.95 y-0.6]);
    draw_text(ax, x0+10.45, y-1.05, ['\eta_{' idx{j} '}'], fs);
    plot(ax, x0 + [10.8 11.45 11.45], [y y into(j)], 'Color', blue, 'LineWidth', 1.1);
    draw_arrow(ax, [x0+11.44 into(j)], [x0+12.1 into(j)], blue);
    if j < 3, yu = y + 0.45; else, yu = y - 0.45; end
    draw_text(ax, x0+11.15, yu, ['{\itU}_{' idx{j} '}'], fs, 'Color', blue);
end
for x = x0 + [2.15 6.2 9.95], draw_dots(ax, x, 3.95, [0 1]); end
draw_box(ax, x0+14.25, 6.2, 4.3, 3.4, {'Randomised', ['Neyman' char(8211) 'Pearson'], 'fusion {\it\phi}({\bfu})'}, fs, pale, k);
draw_arrow(ax, [x0+14.25 4.5], [x0+14.25 3.4]); draw_text(ax, x0+14.85, 3.9, '{\itU}_0', fs+1);
save_figure(fig, folder, 'Figure_1');
end

function range_cell(ax, c, u, w, color, hatch)
% Square cell of side w centred at c along the direction u; hatch: 0 none, 1 lines, 2 crossed lines
v = [-u(2) u(1)]; X = [c-(u+v)*w/2; c+(u-v)*w/2; c+(u+v)*w/2; c-(u-v)*w/2];
patch(X(:,1), X(:,2), color, 'Parent', ax, 'EdgeColor', 'k', 'LineWidth', 0.7);
for t = (-0.25:0.25:0.25)*(hatch > 0)*w
    if hatch > 0, plot(ax, c(1)+t*u(1)+[-1 1]*v(1)*w/2, c(2)+t*u(2)+[-1 1]*v(2)*w/2, 'k', 'LineWidth', 0.5); end
    if hatch > 1, plot(ax, c(1)+t*v(1)+[-1 1]*u(1)*w/2, c(2)+t*v(2)+[-1 1]*u(2)*w/2, 'k', 'LineWidth', 0.5); end
end
end
