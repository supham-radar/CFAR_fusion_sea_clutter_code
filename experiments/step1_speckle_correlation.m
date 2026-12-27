function step1_speckle_correlation(cfg)
%STEP1_SPECKLE_CORRELATION  Speckle range correlation rho_sp(1), rho_sp(2) (Section 2.4; Table 3).
%   For every node and record the intensity is divided by the moving-average texture estimate; for a
%   complex Gaussian speckle the intensity correlation is then rho_sp(d)^2.
%   Output : speckle_correlation.mat
%     RSP [records x nodes x 2 distances] estimates per node,  rho_sp_pooled = median over nodes and records
%   The pooled values, rounded to two decimals, are cfg.rho_sp in Config_Paper.m.
nr = numel(cfg.run_list); R.RSP = nan(nr, 3, 2);
for ir = 1:nr
    name = cfg.records{cfg.run_list(ir)};
    [P, valid] = load_record(cfg, name); if isempty(P), continue; end
    tag = sprintf('speckle_%02d_%s', ir, name); key = checkpoint_key(cfg, {}, P, valid, false);
    [R, found] = checkpoint_load(cfg, tag, key, R, ir); if found, continue; end
    for n = 1:3
        X = max(P{n}(valid,:), realmin); X = X ./ range_profile(X);
        Y = X ./ moving_average_excl(X, cfg.n_avg, cfg.n_gap);
        Y = Y - mean(Y, 1); v = mean(Y.^2, 1);
        for d = 1:2
            c = mean(mean(Y(:,1:end-d) .* Y(:,1+d:end))) / sqrt(mean(v(1:end-d) .* v(1+d:end)));
            R.RSP(ir,n,d) = sqrt(max(c, 0));
        end
    end
    fprintf('%s  rho_sp(1) = %.2f %.2f %.2f | rho_sp(2) = %.2f %.2f %.2f\n', name, R.RSP(ir,:,1), R.RSP(ir,:,2));
    checkpoint_save(cfg, tag, key, R, ir);
end
v1 = R.RSP(:,:,1); v2 = R.RSP(:,:,2);
rho_sp_pooled = [median(v1(isfinite(v1))), median(v2(isfinite(v2)))];
fprintf('Pooled over nodes and records: rho_sp(1) = %.3f, rho_sp(2) = %.3f\n', rho_sp_pooled);
records = cfg.records(cfg.run_list);
save_results(cfg, 'speckle_correlation.mat', struct('RSP', R.RSP, 'rho_sp_pooled', rho_sp_pooled, 'records', {records}));
end
