function r = invert_corr_map(h, grid, v)
%INVERT_CORR_MAP  Latent correlation r such that h(r) = v (linear interpolation, clipped to the range of h).
h = h + (1:numel(h))*1e-12;                        % strictly increasing, required by interp1
r = interp1(h, grid, min(max(v, h(1)), h(end)));
end
