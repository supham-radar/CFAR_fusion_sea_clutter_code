function step3_model_comparison(cfg)
%STEP3_MODEL_COMPARISON  Node-level predictions of the benchmark models, CA-CFAR (Section 2.6; Table 5).
%   Requires node_prediction_CA.mat (step 2). Models, in the order of Table 5:
%     1 Independent   : texture and speckle independent between cells, independent nodes (kappa = 0)
%     2 Abraham + CA  : one latent field common to all nodes (c_ij = 1), no range correlation
%     3 t copula      : bivariate t copula on the CFAR statistics, empirical marginals
%     4 Proposed      : copied from step 2
%   Output : model_comparison.mat
%     PFq [record x node x level x model]  predicted P_FA/p (NaN for the t copula)
%     KNq, KOq [record x pair x level x model]  predicted kappa, nominal / oracle threshold
%     COPT [record x pair x 2]  correlation and degrees of freedom of the t copula
fprintf('\n=== Step 3: comparison with benchmark models ===\n');
ref = load(fullfile(cfg.results_dir, 'node_prediction_CA.mat'));
records = cfg.records(cfg.run_list);
if ~isequal(ref.records(:), records(:))
    error('node_prediction_CA.mat was computed for other records; run step 2 with the same cfg.run_list.');
end
M = cfg.M; Kp = cfg.node.n_mc; p_list = cfg.node.p_list; np = numel(p_list); nr = numel(records);
models = {'Independent', 'Abraham + CA', 't copula', 'Proposed'};
R.PFq = nan(nr, 3, np, 4); R.KNq = R.PFq; R.KOq = R.PFq; R.COPT = nan(nr, 3, 2);     % first dimension = record
rng(cfg.compare.seed); zA = randn(cfg.n_map, 1); zB = randn(cfg.n_map, 1);

for ir = 1:nr
    [P, valid] = load_record(cfg, records{ir}); if isempty(P), continue; end
    tag = sprintf('models_%02d_%s', ir, records{ir}); key = checkpoint_key(cfg, {'node', 'compare'}, P, valid, true);
    key.step2 = {ref.PFp(ir,:), ref.KNp(ir,:), ref.KOp(ir,:)};
    [R, found] = checkpoint_load(cfg, tag, key, R, ir); if found, continue; end
    t0 = tic; mdl = cell(1,3); T = cell(1,3);
    for n = 1:3
        Pg = max(P{n}(valid,:), realmin);
        mdl{n} = fit_node_model(Pg, cfg, zA, zB); T{n} = cfar_statistic(Pg, 'CA', cfg);
        % Independent: test cell and M reference cells with independent texture and speckle
        g0 = randn(Kp, 2); B = [texture(g0(:,1), mdl{n}), texture(randn(Kp, M), mdl{n})];
        for ip = 1:np
            R.PFq(ir,n,ip,1) = mean(pfa_iid(B, nominal_threshold(p_list(ip), 'CA', cfg), M))/p_list(ip);
        end
        R.PFq(ir,n,:,2) = R.PFq(ir,n,:,1);                 % Abraham + CA has the same marginals
    end
    R.KNq(ir,:,:,1) = 0; R.KOq(ir,:,:,1) = 0;
    R.PFq(ir,:,:,4) = ref.PFp(ir,:,:); R.KNq(ir,:,:,4) = ref.KNp(ir,:,:); R.KOq(ir,:,:,4) = ref.KOp(ir,:,:);

    % Abraham + CA: the same Gaussian field for the three nodes; column 1 = test cell
    g = randn(Kp, M+1); PN = cell(np, 3); PO = cell(np, 3);
    for n = 1:3
        B = texture(g, mdl{n});
        for ip = 1:np
            PN{ip,n} = pfa_iid(B, nominal_threshold(p_list(ip), 'CA', cfg), M);
            PO{ip,n} = pfa_iid(B, calibrate_iid(B, p_list(ip), M), M);
        end
    end
    % These draws are not used. They keep the random stream identical to that of the published run, which
    % also evaluated another model at this point.
    randn(Kp, 3 + 3*cfg.Dw);

    for q = 1:3
        i = cfg.pairs(q,1); j = cfg.pairs(q,2);
        [U, id] = copula_ranks({T{i}, T{j}}, cfg.copula_thin);
        [Rt, nu] = copulafit('t', U(id,:), 'Method', 'ApproximateML'); R.COPT(ir,q,:) = [Rt(1,2), nu];
        for ip = 1:np
            R.KNq(ir,q,ip,2) = kappa_model(PN{ip,i}, PN{ip,j});
            R.KOq(ir,q,ip,2) = kappa_model(PO{ip,i}, PO{ip,j});
            eta = nominal_threshold(p_list(ip), 'CA', cfg);
            R.KNq(ir,q,ip,3) = kappa_t(mean(T{i}(:) >= eta), mean(T{j}(:) >= eta), Rt(1,2), nu);
            R.KOq(ir,q,ip,3) = kappa_t(p_list(ip), p_list(ip), Rt(1,2), nu);
        end
    end
    fprintf('%s  1+kappa12 at %.0e: measured %.1f | Abraham + CA %.1f | t copula %.1f | proposed %.1f (%.0f s)\n', ...
            records{ir}, p_list(end), 1 + ref.KNm(ir,1,end), 1 + R.KNq(ir,1,end,2), 1 + R.KNq(ir,1,end,3), 1 + R.KNq(ir,1,end,4), toc(t0));
    checkpoint_save(cfg, tag, key, R, ir);
end
R.p_list = p_list; R.models = models; R.records = records;
save_results(cfg, 'model_comparison.mat', R);
end

function P = pfa_iid(B, eta, M)
% P(alarm | texture) of CA-CFAR when the speckle is independent between cells; B(:,1) = test cell
P = exp(-sum(log1p(eta/M * B(:,2:end)./B(:,1)), 2));
end

function eta = calibrate_iid(B, p, M)
eta = exp(fzero(@(x) log(mean(pfa_iid(B, exp(x), M))) - log(p), [log(0.05), log(1e7)]));
end

function k = kappa_t(pi_, pj, r, nu)
% kappa of a bivariate t copula for marginal false alarm probabilities pi_, pj (upper tail)
k = mvtcdf([tinv(pi_, nu) tinv(pj, nu)], [1 r; r 1], nu)/(pi_*pj) - 1;
end
