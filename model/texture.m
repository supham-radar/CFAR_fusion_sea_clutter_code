function t = texture(g, mdl)
%TEXTURE  Map a standard Gaussian field g to texture, tau = F^{-1}(Phi(g)), with the empirical F.
u = normcdf(min(max(g, -8.5), 8.5)); u = min(max(u, mdl.u(1)), mdl.u(end));
t = reshape(interp1(mdl.u, mdl.tau, u(:)), size(g));
end
