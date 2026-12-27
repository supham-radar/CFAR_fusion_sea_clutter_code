function [U, id] = copula_ranks(T, thin)
%COPULA_RANKS  Pseudo-observations of the CFAR statistics and the subsample used to fit the copulas.
%   T : cell of arrays [pulses x cells] of equal size;  U : ranks/(N+1), one column per node
%   id: rows of U on one pulse out of 'thin', at most 3e4 points drawn at random
N = numel(T{1}); U = zeros(N, numel(T));
for n = 1:numel(T)
    [~, o] = sort(T{n}(:)); r = zeros(N, 1); r(o) = 1:N; U(:,n) = r/(N + 1);
end
keep = false(size(T{1})); keep(1:thin:end, :) = true; id = find(keep(:));
if numel(id) > 3e4, id = id(randperm(numel(id), 3e4)); end
end
