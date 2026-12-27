function h = texture_corr_map(ma, mb, grid, zA, zB)
%TEXTURE_CORR_MAP  Correlation of the log textures as a function of the latent Gaussian correlation.
%   h(k) is the Monte Carlo correlation of log tau_a and log tau_b when their latent Gaussian
%   variables have correlation grid(k). The map is made non-decreasing so that it can be inverted.
la = log(texture(zA, ma)); la = la - mean(la); va = mean(la.^2); h = zeros(size(grid));
for k = 1:numel(grid)
    r = grid(k); lb = log(texture(r*zA + sqrt(max(1 - r^2, 0))*zB, mb)); lb = lb - mean(lb);
    h(k) = mean(la .* lb) / sqrt(va * mean(lb.^2));
end
h = cummax(h);
end
