function S = sym_sqrt(R)
%SYM_SQRT  Symmetric square root of a correlation matrix; negative eigenvalues are set to zero.
[V, D] = eig((R + R.')/2); S = V * diag(sqrt(max(diag(D), 0))) * V.'; S = (S + S.')/2;
end
