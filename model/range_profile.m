function g = range_profile(P)
%RANGE_PROFILE  Mean intensity against range, smoothed by a quadratic fit of its logarithm [1 x cells].
k = (1:size(P,2)) - (size(P,2) + 1)/2;
g = exp(polyval(polyfit(k, log(mean(P, 1)), 2), k));
end
