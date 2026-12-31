function step8_low_level_check(cfg)
%STEP8_LOW_LEVEL_CHECK  Local P_FA predicted by the model where the measured one is 1e-5 (Section 4.4).
%   For each node, the model is fitted on the whole record and the threshold is set on the data so that the measured
%   local P_FA equals cfg.low.p; the model then predicts the P_FA at this threshold. The mean over the texture windows is
%   computed by importance sampling: in half of the samples the latent input of the test cell is shifted, and the
%   samples are reweighted by the likelihood ratio.
%   Output : low_level_check.mat
%     RATIO, SE [record x node]  predicted / measured local P_FA, and its Monte Carlo standard error
%     ETA, NFA  [record x node]  threshold, and number of false alarms of the measurement
fprintf('\n=== Step 8: local P_FA of %.0e ===\n', cfg.low.p);
s = cfg.low; Rsp = speckle_matrix(cfg); nr = numel(s.run_list); ic = cfg.W + 1; nh = floor(s.n_mc/2);
R.RATIO = nan(nr, 3); R.SE = R.RATIO; R.ETA = R.RATIO; R.NFA = R.RATIO;
rng(s.seed); zA = randn(cfg.n_map, 1); zB = randn(cfg.n_map, 1);
for ir = 1:nr
    name = cfg.records{s.run_list(ir)}; [P, valid] = load_record(cfg, name); if isempty(P), continue; end
    for n = 1:3
        Pg = max(P{n}(valid,:), realmin); mdl = fit_node_model(Pg, cfg, zA, zB);
        T = cfar_statistic(Pg, 'CA', cfg); v = sort(T(:)); eta = v(ceil((1 - s.p)*numel(v))); measured = mean(T(:) >= eta);
        p = zeros(1, s.n_run);
        for k = 1:s.n_run
            z = randn(s.n_mc, cfg.Dw); z(1:nh,ic) = z(1:nh,ic) + s.shift;
            w = 1 ./ (1 - nh/s.n_mc + nh/s.n_mc*exp(s.shift*z(:,ic) - s.shift^2/2));       % likelihood ratio
            p(k) = mean(w .* cond_pfa(window_data(texture(z*mdl.S, mdl), Rsp, 'CA', cfg), eta));
        end
        R.RATIO(ir,n) = mean(p)/measured; R.SE(ir,n) = std(p)/sqrt(s.n_run)/measured; R.ETA(ir,n) = eta; R.NFA(ir,n) = sum(T(:) >= eta);
    end
    fprintf('%s  predicted / measured local P_FA: N1 %.3f, N2 %.3f, N3 %.3f\n', name, R.RATIO(ir,:));
end
R.p = s.p; R.records = cfg.records(s.run_list);
save_results(cfg, 'low_level_check.mat', R);
end
