function eta = calibrate_threshold(D, p, weight)
%CALIBRATE_THRESHOLD  Oracle threshold of the model: mean of P(alarm | texture) equal to p.
%   weight : optional importance-sampling weights of the samples (default 1)
if nargin < 3, weight = 1; end
hi = log(1e4);
while log_mean_pfa(D, exp(hi), weight) > log(p) && hi < log(1e12), hi = hi + log(10); end
eta = exp(fzero(@(x) log_mean_pfa(D, exp(x), weight) - log(p), [log(0.1), hi]));
end

function L = log_mean_pfa(D, eta, weight)
v = log_cond_pfa(D, eta); m = max(v); L = m + log(mean(weight.*exp(v - m)));
end
