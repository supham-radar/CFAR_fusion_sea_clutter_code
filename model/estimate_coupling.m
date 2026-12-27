function c = estimate_coupling(Li, Lj, mi, mj, grid, zA, zB)
%ESTIMATE_COUPLING  Same-cell coupling coefficient c_ij between the latent fields of two nodes.
%   Li, Lj : log textures from FIT_NODE_MODEL, same pulses; cells are paired from the centre
%   mi, mj : node models;  grid : values of c on which the correlation map is tabulated
ci = round(size(Li,2)/2); cj = round(size(Lj,2)/2);
h = min(floor((size(Li,2)-1)/2), floor((size(Lj,2)-1)/2));
rho = mean(mean(Li(:, ci + (-h:h)) .* Lj(:, cj + (-h:h)))) / sqrt(mean(Li(:).^2) * mean(Lj(:).^2));
c = invert_corr_map(texture_corr_map(mi, mj, grid, zA, zB), grid, rho);
end
