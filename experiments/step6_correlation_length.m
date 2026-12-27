function step6_correlation_length(cfg)
%STEP6_CORRELATION_LENGTH  Curves of Figure 5: effect of the texture correlation length (no NetRAD data).
%   Model: two identical nodes, K texture (shape nu), clutter-to-noise ratio CNR, latent range correlation
%   r(d) = exp(-(d/L)^2), same-cell coupling c'_12, correlated speckle, CA-CFAR. The probabilities are
%   computed by importance sampling: the latent inputs at the test cell are shifted at both nodes by an
%   amplitude drawn from cfg.sim.shift with probabilities cfg.sim.shift_prob, and each sample is weighted
%   by the inverse density ratio. The settings are in cfg.sim (Config_Paper.m).
%   Output : figure5_curves.mat, arrays [length L x level p]
%     pf            actual / nominal local P_FA
%     kn, bound_n   1+kappa_12 with the nominal threshold and its upper bound (Gebelein)
%     ko, bound_o   1+kappa_12 with the oracle threshold and its upper bound
%     sd_*          relative standard deviation between the independent runs
s = cfg.sim; nL = numel(s.L); ns = numel(s.seeds); np = numel(s.p);
fprintf('\n=== Step 6: effect of the texture correlation length (%d runs of %d windows for each L) ===\n', ns, s.n_mc);
Rsp = speckle_matrix(cfg); keys = {'pf', 'kn', 'ko', 'bound_n', 'bound_o'};
R.runs = nan(nL, ns, np, numel(keys));                       % first dimension = correlation length
for i = 1:nL
    tag = sprintf('simulation_%02d', i); key = checkpoint_key(cfg, {'sim'}, [], [], false);
    [R, found] = checkpoint_load(cfg, tag, key, R, i); if found, continue; end
    t0 = tic;
    for j = 1:ns, R.runs(i,j,:,:) = one_run(s.L(i), s.seeds(j), s, Rsp, cfg); end
    fprintf('L = %g done, %.0f s\n', s.L(i), toc(t0));
    checkpoint_save(cfg, tag, key, R, i);
end
all_runs = permute(R.runs, [2 1 3 4]);
out = struct('L', s.L, 'p', s.p, 'samples', s.n_mc, 'runs', ns);
for k = 1:numel(keys)
    v = all_runs(:,:,:,k);
    out.(keys{k}) = reshape(mean(v, 1), nL, np);
    out.(['sd_' keys{k}]) = reshape(std(v, 0, 1) ./ mean(v, 1), nL, np);
end
save_results(cfg, 'figure5_curves.mat', out);
end

function out = one_run(L, seed, s, Rsp, cfg)
% One independent run for one correlation length; out = [level x (pf, kn, ko, bound_n, bound_o)]
rng(seed); n = s.n_mc; D = cfg.Dw; ic = cfg.W + 1; c = s.c12;
r = exp(-((0:D-1)/L).^2);                                   % L = Inf gives r = 1
S = sym_sqrt(toeplitz(r) + 1e-9*eye(D));
b = (1 - c)/sqrt(1 - c^2);                                  % shift of e that gives the same shift at node 2
edges = cumsum(s.shift_prob); a = s.shift(1 + sum(rand(n,1) > edges(1:end-1), 2)).';
w1 = randn(n, D); e = randn(n, D);
w1(:,ic) = w1(:,ic) + a; e(:,ic) = e(:,ic) + a*b;
t = w1(:,ic) + b*e(:,ic);
weight = 1 ./ (exp(t*s.shift - s.shift.^2*(1 + b^2)/2) * s.shift_prob(:));
w2 = c*w1 + sqrt(1 - c^2)*e; clear e
D1 = window_data(background(w1*S, s), Rsp, 'CA', cfg);
D2 = window_data(background(w2*S, s), Rsp, 'CA', cfg);
out = nan(numel(s.p), 5);
for k = 1:numel(s.p)
    p = s.p(k); eta = nominal_threshold(p, 'CA', cfg);
    [out(k,1), out(k,2), out(k,4)] = joint(cond_pfa(D1, eta), cond_pfa(D2, eta), weight, c);
    out(k,1) = out(k,1)/p;
    eta = calibrate_threshold(D1, p, weight);               % identical nodes: the same threshold
    [~, out(k,3), out(k,5)] = joint(cond_pfa(D1, eta), cond_pfa(D2, eta), weight, c);
end
end

function B = background(g, s)
% Background power (K texture plus noise, mean 1) from the latent Gaussian field; both tails kept accurate
tau = zeros(size(g)); up = g > 0;
tau(up)  = gammaincinv(0.5*erfc(g(up)/sqrt(2)), s.nu, 'upper')/s.nu;
tau(~up) = gammaincinv(0.5*erfc(-g(~up)/sqrt(2)), s.nu, 'lower')/s.nu;
f = s.CNR/(1 + s.CNR); B = f*tau + (1 - f);
end

function [p, k, bound] = joint(P1, P2, weight, c)
% Mean marginal probability, 1+kappa_12 and its upper bound 1 + c'_12 CV_1 CV_2
p1 = mean(weight.*P1); p2 = mean(weight.*P2); p = (p1 + p2)/2;
s1 = sqrt(max(mean(weight.*P1.^2) - p1^2, 0)); s2 = sqrt(max(mean(weight.*P2.^2) - p2^2, 0));
k = mean(weight.*P1.*P2)/(p1*p2); bound = 1 + c*s1*s2/(p1*p2);
end
