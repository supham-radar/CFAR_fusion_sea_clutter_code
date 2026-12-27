function k = kappa_model(Pi, Pj)
%KAPPA_MODEL  kappa_ij = E[P_i P_j]/(E[P_i]E[P_j]) - 1 from conditional false alarm probabilities.
k = mean(Pi.*Pj)/(mean(Pi)*mean(Pj)) - 1;
end
