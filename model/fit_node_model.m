function [mdl, logtex] = fit_node_model(Pg, cfg, zA, zB)
%FIT_NODE_MODEL  Estimate the texture model of one node from its intensity (Section 2.4).
%   Pg     : intensity [valid pulses x cells], strictly positive
%   zA, zB : independent standard normal columns used by TEXTURE_CORR_MAP
%   mdl    : structure with
%     .u, .tau   empirical quantile function of the estimated texture (mean 1)
%     .r         latent Gaussian range correlation r(d), d = 0..2W
%     .S         symmetric square root of the Toeplitz matrix of r
%     .sd_log    standard deviation of the log texture
%   logtex : log texture with the mean of each cell removed [pulses x cells]

% intensity divided by its smoothed range profile (quadratic in log power)
X = Pg ./ range_profile(Pg); X = X / mean(X(:));

% texture estimate and its empirical distribution
tex = moving_average_excl(X, cfg.n_avg, cfg.n_gap);
ts = tex ./ mean(tex, 1); ts = sort(ts(:)); ts = ts / mean(ts);
mdl.u = ((1:cfg.n_quantiles)' - 0.5) / cfg.n_quantiles;
mdl.tau = ts(ceil(mdl.u * numel(ts)));
mdl.sd_log = std(log(ts), 1);

% range correlation of the log texture, mapped back to the latent Gaussian field
logtex = log(tex); logtex = logtex - mean(logtex, 1);
c = zeros(1, cfg.Dw-1);
for d = 1:cfg.Dw-1
    A = logtex(:,1:end-d) .* logtex(:,1+d:end); c(d) = mean(A(:)) / mean(logtex(:).^2);
end
grid = -0.98:0.02:1;
mdl.r = [1, invert_corr_map(texture_corr_map(mdl, mdl, grid, zA, zB), grid, c)];
mdl.S = sym_sqrt(toeplitz(mdl.r));
end
