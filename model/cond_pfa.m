function P = cond_pfa(D, eta)
%COND_PFA  P(alarm | texture) for each sample of WINDOW_DATA at threshold multiplier eta.
P = exp(log_cond_pfa(D, eta));
end
