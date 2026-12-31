function [phi, pd] = np_rule(m0, m1, alpha0)
%NP_RULE  Randomised Neyman-Pearson rule on the 8 decision vectors at one threshold triple.
%   m0, m1 : probabilities of the decision vectors under H0 and H1 [1 x 8];  alpha0 : design level of P_FA
%   phi(v) = probability of deciding H1 for decision vector v;  pd : P_D of the rule under m1
lr = m1 ./ max(m0, 1e-300); lr(m0 <= 0 & m1 > 0) = Inf;
[~, order] = sort(lr, 'descend'); phi = zeros(1, 8); used = 0;
for v = order
    if used + m0(v) <= alpha0, phi(v) = 1; used = used + m0(v);
    else, phi(v) = (alpha0 - used) / m0(v); break; end
end
pd = sum(m1 .* phi);
end
