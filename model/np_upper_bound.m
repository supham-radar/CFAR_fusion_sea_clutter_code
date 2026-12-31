function [pd, pf_hull, pd_hull] = np_upper_bound(m0, m1, alpha)
%NP_UPPER_BOUND  Upper bound on P_D at a global P_FA equal to alpha, for each element of alpha (Section 3.3).
%   m0, m1 : probabilities of the 8 decision vectors under H0 and H1 [threshold triple x 8]
%   For each triple, the vertices of the NP receiver operating characteristic (ROC) are the cumulative sums of m0 and
%   m1 in order of decreasing likelihood ratio. The bound is the upper boundary of the convex hull of the ROCs of all
%   the triples: it also covers random mixing of rules with different thresholds.
%   pf_hull, pd_hull : vertices of this boundary, in increasing order of P_FA
lr = m1 ./ max(m0, 1e-300); lr(m0 <= 0 & m1 > 0) = Inf; [~, order] = sort(lr, 2, 'descend');
i = sub2ind(size(m0), repmat((1:size(m0,1)).', 1, size(m0,2)), order);
x = min(cumsum(m0(i), 2), 1); y = min(cumsum(m1(i), 2), 1); x(:,end) = 1; y(:,end) = 1;
[x, ~, group] = unique([0; x(:)]); y = accumarray(group, [0; y(:)], [], @max);     % highest point at each P_FA
hull = zeros(numel(x), 1); n = 0;                               % indices of the vertices kept so far
for j = 1:numel(x)
    while n >= 2                                                % drop the last vertex if it is not above the chord
        a = hull(n-1); b = hull(n);
        if (y(b) - y(a))*(x(j) - x(b)) > (y(j) - y(b))*(x(b) - x(a)), break; end
        n = n - 1;
    end
    n = n + 1; hull(n) = j;
end
pf_hull = x(hull(1:n)); pd_hull = y(hull(1:n));
pd = reshape(interp1(pf_hull, pd_hull, alpha(:)), size(alpha));
end
