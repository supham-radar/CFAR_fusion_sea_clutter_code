function [label, style] = scheme_styles()
%SCHEME_STYLES  Names and line styles of the five fusion schemes in Figures 7 and 8, in the order of Table 6.
label = {'Independent (estimated marginals)', 'Abraham + CA', '{\itt} copula', 'Direct counting (reference)', 'Proposed'};
color = [123 50 148; 192 57 43; 27 158 119; 230 159 0; 33 113 181]/255; marker = 'sx^od'; line = {'--', ':', '-.', '-.', '-'};
style = cell(1, 5);
for m = 1:5
    face = 'w'; width = 1.0; if m == 5, face = color(m,:); width = 1.5; end
    style{m} = {'LineStyle', line{m}, 'Marker', marker(m), 'Color', color(m,:), 'MarkerFaceColor', face, 'MarkerSize', 4, 'LineWidth', width};
end
end
