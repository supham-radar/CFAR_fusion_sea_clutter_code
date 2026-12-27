function eta = nominal_threshold(p, detector, cfg)
%NOMINAL_THRESHOLD  Threshold multiplier giving P_FA = p in homogeneous Rayleigh clutter.
%   detector: 'CA' (statistic = test cell / mean of the reference cells) or
%             'OS' (statistic = test cell / q-th smallest reference cell)
if strcmp(detector, 'OS')
    i = 0:cfg.q-1; f = @(x) sum(log((cfg.M - i) ./ (cfg.M - i + exp(x)))) - log(p);
    eta = exp(fzero(f, [log(1e-3), log(1e4)]));
else
    eta = cfg.M*(p.^(-1/cfg.M) - 1);
end
end
