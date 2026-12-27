function B = moving_average_excl(X, K, gap)
%MOVING_AVERAGE_EXCL  Two-sided moving average in time that excludes the central pulses.
%   B(t,:) = mean of X over the pulses t-K..t-gap-1 and t+gap+1..t+K, truncated at both ends
%   of the record. X is [pulses x cells].
T = size(X, 1); cs = [zeros(1, size(X, 2)); cumsum(X, 1)]; t = (1:T)';
clip = @(a) min(max(a, 0), T);
a1 = clip(t-K-1); b1 = clip(t-gap-1); a2 = clip(t+gap); b2 = clip(t+K);
total = (cs(b1+1,:) - cs(a1+1,:)) + (cs(b2+1,:) - cs(a2+1,:));
B = total ./ ((b1 - a1) + (b2 - a2));
end
