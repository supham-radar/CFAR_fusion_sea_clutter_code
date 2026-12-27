function step2_node_prediction(cfg, detector)
%STEP2_NODE_PREDICTION  Fit the model on whole records and compare its predictions with measurements.
%   detector : 'CA' or 'OS'
%   For each record: texture model of each node, coupling c_ij, local false alarm probability and
%   1+kappa_ij with the nominal and the oracle threshold, each predicted by the model and measured on
%   the data, with 95% block-bootstrap confidence intervals of the measurements.
%   Output : node_prediction_<detector>.mat (Tables 3 and 4, Figure 6)
%     PFm, PFp, PFlo, PFhi [record x node x level]  P_FA/p: measured, predicted, confidence limits
%     KNm, KNp, KNlo, KNhi [record x pair x level]  kappa, nominal threshold
%     KOm, KOp, KOlo, KOhi [record x pair x level]  kappa, oracle threshold
%     CC [record x pair] coupling c_ij;  RHAT [record x node x 2W] r(d), d = 1..2W;  SDLOG [record x node]
fprintf('\n=== Step 2: node-level prediction, %s-CFAR ===\n', detector);
s = cfg.node; Rsp = speckle_matrix(cfg); W = cfg.W;
nr = numel(cfg.run_list); np = numel(s.p_list);
for name = {'PFm','PFp','PFlo','PFhi', 'KNm','KNp','KNlo','KNhi', 'KOm','KOp','KOlo','KOhi'}, R.(name{1}) = nan(nr, 3, np); end
R.CC = nan(nr, 3); R.RHAT = nan(nr, 3, cfg.Dw-1); R.SDLOG = nan(nr, 3);      % first dimension = record
rng(s.seed); zA = randn(cfg.n_map, 1); zB = randn(cfg.n_map, 1);

for ir = 1:nr
    name = cfg.records{cfg.run_list(ir)};
    [P, valid] = load_record(cfg, name); if isempty(P), continue; end
    tag = sprintf('node_%s_%02d_%s', detector, ir, name); key = checkpoint_key(cfg, {'node'}, P, valid, true);
    [R, found] = checkpoint_load(cfg, tag, key, R, ir); if found, continue; end
    t0 = tic;
    % bootstrap: the same resampled 5 s blocks for all nodes and cells
    blk = ceil(find(valid)/s.n_block); nb = max(blk); draw = randi(nb, nb, s.n_boot);
    mdl = cell(1,3); logtex = cell(1,3); T = cell(1,3);
    for n = 1:3
        Pg = max(P{n}(valid,:), realmin);
        [mdl{n}, logtex{n}] = fit_node_model(Pg, cfg, zA, zB);
        R.RHAT(ir,n,:) = mdl{n}.r(2:end); R.SDLOG(ir,n) = mdl{n}.sd_log;
        T{n} = cfar_statistic(Pg, detector, cfg);
        D = window_data(texture(randn(s.n_mc, cfg.Dw) * mdl{n}.S, mdl{n}), Rsp, detector, cfg);
        for ip = 1:np
            p = s.p_list(ip); eta = nominal_threshold(p, detector, cfg); U = T{n} >= eta;
            R.PFm(ir,n,ip) = mean(U(:))/p; R.PFp(ir,n,ip) = mean(cond_pfa(D, eta))/p;
            a = accumarray(blk, sum(U, 2), [nb 1]); m = accumarray(blk, size(U,2), [nb 1]);
            v = sum(a(draw), 1) ./ sum(m(draw), 1) / p;
            R.PFlo(ir,n,ip) = prctile(v, 2.5); R.PFhi(ir,n,ip) = prctile(v, 97.5);
        end
    end
    for q = 1:3
        i = cfg.pairs(q,1); j = cfg.pairs(q,2);
        c = estimate_coupling(logtex{i}, logtex{j}, mdl{i}, mdl{j}, s.r_grid, zA, zB); R.CC(ir,q) = c;
        % latent fields g_i = eps_i*S_i with same-cell correlation c' of the innovations, chosen so
        % that the correlation of g_i and g_j in the test cell equals c
        cp = max(min(c / (mdl{i}.S(W+1,:) * mdl{j}.S(:,W+1)), 1), -1); sg = sign(cp) + (cp == 0);
        z = randn(s.n_mc, cfg.Dw);
        gi = (sqrt(abs(cp))*z    + sqrt(1-abs(cp))*randn(s.n_mc, cfg.Dw)) * mdl{i}.S;
        gj = (sg*sqrt(abs(cp))*z + sqrt(1-abs(cp))*randn(s.n_mc, cfg.Dw)) * mdl{j}.S;
        Di = window_data(texture(gi, mdl{i}), Rsp, detector, cfg);
        Dj = window_data(texture(gj, mdl{j}), Rsp, detector, cfg);
        for ip = 1:np
            p = s.p_list(ip); eta = nominal_threshold(p, detector, cfg);
            [R.KNm(ir,q,ip), R.KNlo(ir,q,ip), R.KNhi(ir,q,ip)] = kappa_measured(T{i} >= eta, T{j} >= eta, blk, nb, draw);
            [R.KOm(ir,q,ip), R.KOlo(ir,q,ip), R.KOhi(ir,q,ip)] = kappa_measured(T{i} >= oracle(T{i}, p), T{j} >= oracle(T{j}, p), blk, nb, draw);
            R.KNp(ir,q,ip) = kappa_model(cond_pfa(Di, eta), cond_pfa(Dj, eta));
            R.KOp(ir,q,ip) = kappa_model(cond_pfa(Di, calibrate_threshold(Di, p)), cond_pfa(Dj, calibrate_threshold(Dj, p)));
        end
    end
    fprintf('%s  c12 = %.2f | P_FA/p at %.0e, measured/predicted: N1 %.1f/%.1f, N2 %.1f/%.1f, N3 %.1f/%.1f | 1+kappa12: %.1f/%.1f (%.0f s)\n', ...
            name, R.CC(ir,1), s.p_list(end), reshape([R.PFm(ir,:,end); R.PFp(ir,:,end)], 1, []), 1+R.KNm(ir,1,end), 1+R.KNp(ir,1,end), toc(t0));
    checkpoint_save(cfg, tag, key, R, ir);
end
R.p_list = s.p_list; R.detector = detector; R.records = cfg.records(cfg.run_list);
save_results(cfg, ['node_prediction_' detector '.mat'], R);
end

function t = oracle(T, p)
% empirical (1-p) quantile of the statistic
v = sort(T(:)); t = v(ceil((1-p)*numel(v)));
end

function [k, lo, hi] = kappa_measured(A, B, blk, nb, draw)
% kappa of two decision arrays and its 95% block-bootstrap interval (threshold kept fixed)
k = mean(A(:) & B(:)) / (mean(A(:)) * mean(B(:))) - 1;
a = accumarray(blk, sum(A, 2), [nb 1]); b = accumarray(blk, sum(B, 2), [nb 1]);
ab = accumarray(blk, sum(A & B, 2), [nb 1]); m = accumarray(blk, size(A,2), [nb 1]);
v = sum(ab(draw),1) .* sum(m(draw),1) ./ (sum(a(draw),1) .* sum(b(draw),1)) - 1;
lo = prctile(v, 2.5); hi = prctile(v, 97.5);
end
