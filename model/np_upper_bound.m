function pd = np_upper_bound(m0, m1, alpha)
%NP_UPPER_BOUND  Largest P_D attainable at a global P_FA equal to alpha, for each element of alpha.
%   m0, m1 : probabilities of the 8 decision vectors under H0 and H1 [threshold triple x 8]
%   For each triple, the randomised NP rule is applied to the decision vectors ordered by decreasing likelihood
%   ratio; the bound is the maximum over the triples.
lr = m1 ./ max(m0, 1e-300); lr(m0 <= 0 & m1 > 0) = Inf; [~, order] = sort(lr, 2, 'descend');
i = sub2ind(size(m0), repmat((1:size(m0,1)).', 1, size(m0,2)), order); a = m0(i); b = m1(i);
used = cumsum(a, 2) - a; pd = zeros(size(alpha));               % used: P_FA spent before each decision vector
for k = 1:numel(alpha)
    phi = min(max((alpha(k) - used) ./ max(a, 1e-300), 0), 1); phi(a <= 0) = used(a <= 0) <= alpha(k);
    pd(k) = max(sum(phi .* b, 2));
end
end
