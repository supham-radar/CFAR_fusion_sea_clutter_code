function Mh = counting_table(T, eta)
%COUNTING_TABLE  Relative frequencies of the decision vectors for every threshold triple (eta increases or decreases)
ng = numel(eta); L = cell(1,3);
for n = 1:3
    x = T{n}(:); L{n} = zeros(size(x));
    for k = 1:ng, L{n} = L{n} + (x >= eta(k)); end         % number of thresholds exceeded
end
H = accumarray([L{1} L{2} L{3}] + 1, 1, [ng+1 ng+1 ng+1]) / numel(L{1});
rk = arrayfun(@(k) sum(eta <= eta(k)), 1:ng);              % x >= eta(k)  <=>  L >= rk(k)
U = decision_vectors(); Mh = zeros(ng, ng, ng, 8);
for i1 = 1:ng
    for i2 = 1:ng
        for i3 = 1:ng
            for v = 1:8
                Mh(i1,i2,i3,v) = sum(sum(sum(H(levels(U(v,1), rk(i1), ng), levels(U(v,2), rk(i2), ng), levels(U(v,3), rk(i3), ng)))));
            end
        end
    end
end
Mh = reshape(Mh, ng^3, 8);
end

function s = levels(u, t, ng)
if u, s = (t:ng) + 1; else, s = (0:t-1) + 1; end
end
