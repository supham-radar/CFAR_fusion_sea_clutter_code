function q = quantile_linear(x, p)
%QUANTILE_LINEAR  Sample quantiles by linear interpolation between order statistics, position 1 + (n-1)p.
%   This is the definition used for the interquartile ranges of the paper; PRCTILE uses another one.
x = sort(x(:)).'; pos = 1 + (numel(x) - 1)*p; i = floor(pos); j = min(i + 1, numel(x));
q = x(i) + (pos - i).*(x(j) - x(i));
end
