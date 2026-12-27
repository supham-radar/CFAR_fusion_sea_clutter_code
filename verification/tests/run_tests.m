function run_tests(cfg)
%RUN_TESTS  Self-test of the main functions; no NetRAD data needed. Called by Run_Paper('test').
%   Stops with an error if a check fails.
rng(1); n = 2000; p = 1e-2; I = eye(cfg.M + 1); Rsp = speckle_matrix(cfg);

% 1. The speckle correlation model passes through rho_sp(1) and rho_sp(2)
report('Speckle correlation at 1 and 2 cells', max(abs(Rsp(1,2:3) - cfg.rho_sp)), 1e-10);

% 2. Independent speckle and constant texture: Lemma 1 gives the nominal P_FA
eta = nominal_threshold(p, 'CA', cfg);
P = cond_pfa(window_data(ones(1, cfg.Dw), I, 'CA', cfg), eta);
report('CA: P_FA in homogeneous clutter (relative error)', abs(P/p - 1), 1e-6);
D = window_data(ones(5*n, cfg.Dw), I, 'OS', cfg);
P = mean(cond_pfa(D, nominal_threshold(p, 'OS', cfg)));
report('OS: P_FA in homogeneous clutter (relative error, Monte Carlo)', abs(P/p - 1), 0.1);

% 3. A scale common to the window removes the dependence: P(alarm | texture) is constant and kappa = 0
scale = exp(randn(n, 1)); P = cond_pfa(window_data(repmat(scale, 1, cfg.Dw), Rsp, 'CA', cfg), eta);
report('Constant scale in the window: kappa', abs(kappa_model(P, P)), 1e-8);

% 4. Lemma 1 against direct simulation of correlated speckle, for one uneven texture
b = exp(0.8*randn(1, cfg.Dw)); P = cond_pfa(window_data(b, Rsp, 'CA', cfg), 5);
idx = window_cells(cfg); ic = cfg.M/2 + 1; ns = 4e5;
w = (randn(ns, cfg.M+1) + 1i*randn(ns, cfg.M+1)) / sqrt(2) * sym_sqrt(Rsp);
X = abs(w).^2 .* b(idx); ref = X; ref(:,ic) = [];
Ps = mean(X(:,ic) >= 5*mean(ref, 2));
report('Lemma 1 against simulation (standard errors)', abs(P - Ps)/sqrt(P*(1 - P)/ns), 4);

% 5. The oracle threshold gives the requested mean P_FA
D = window_data(exp(0.8*randn(n, cfg.Dw)), Rsp, 'CA', cfg);
report('Oracle threshold (relative error)', abs(mean(cond_pfa(D, calibrate_threshold(D, p)))/p - 1), 1e-6);

fprintf('All tests passed.\n');
end

function report(name, value, limit)
fprintf('%-64s %9.2e  (limit %.0e)\n', name, value, limit);
if ~(value <= limit), error('Test failed: %s', name); end
end
