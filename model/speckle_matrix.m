function R = speckle_matrix(cfg)
%SPECKLE_MATRIX  Speckle correlation between the M+1 cells used by the detector.
%   rho_sp(d) = exp(-(d/l)^xi) passes through cfg.rho_sp at d = 1, 2; xi <= 2 guarantees a positive
%   definite matrix. Order of the cells: left reference cells, test cell, right reference cells.
xi = min(max(log2(log(cfg.rho_sp(2))/log(cfg.rho_sp(1))), 0.2), 2);
l  = (-log(cfg.rho_sp(1)))^(-1/xi);
idx = window_cells(cfg);
R = exp(-(abs(idx(:) - idx(:).')/l).^xi);
end
