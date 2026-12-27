function step5_temporal_analysis(cfg)
%STEP5_TEMPORAL_ANALYSIS  Origin of the dependence and stationarity of the background (Sections 4.2, 4.4).
%   CA-CFAR decisions with nominal thresholds. (a) kappa_ij when the decisions of node j are shifted by
%   a lag relative to node i; (b) false alarm rates in blocks of 0.5 s.
%   Output : temporal_analysis.mat
%     KL [record x pair x level x lag]  kappa_ij(lag); KLlo, KLhi: 95% bootstrap limits at lags 0 and +-1 s
%     B  [record x node]  burstiness: 95th percentile / median of the block rates (level 1e-3)
%     DH [record x node]  P_FA of the second half / first half of the record (level 1e-3)
%     RB [record x pair x level]  correlation of the log10 block rates of two nodes
fprintf('\n=== Step 5: temporal analysis ===\n');
s = cfg.time; p_list = cfg.node.p_list; np = numel(p_list); nl = numel(s.lags); nr = numel(cfg.run_list);
R.KL = nan(nr, 3, np, nl); R.KLlo = R.KL; R.KLhi = R.KL;                                % first dimension = record
R.B = nan(nr, 3); R.DH = nan(nr, 3); R.RB = nan(nr, 3, np);
rng(s.seed);
for ir = 1:nr
    name = cfg.records{cfg.run_list(ir)};
    [P, valid] = load_record(cfg, name); if isempty(P), continue; end
    tag = sprintf('temporal_%02d_%s', ir, name); key = checkpoint_key(cfg, {'node', 'time'}, P, valid, true);
    [R, found] = checkpoint_load(cfg, tag, key, R, ir); if found, continue; end
    t0 = tic; Nt = numel(valid); nb = floor(Nt/s.n_block); U = cell(3, np);
    for n = 1:3
        T = cfar_statistic(P{n}, 'CA', cfg);
        for ip = 1:np, U{n,ip} = T >= nominal_threshold(p_list(ip), 'CA', cfg); end
    end
    clear P T
    nc = size(U{1,1}, 2);

    % (a) dependence against lag; only pairs in which both pulses are valid
    for q = 1:3
        for ip = 1:np
            Ui = U{cfg.pairs(q,1), ip}; Uj = U{cfg.pairs(q,2), ip};
            for il = 1:nl
                L = s.lags(il); ii = (max(1, 1-L):min(Nt, Nt-L)).'; jj = ii + L; v = valid(ii) & valid(jj);
                blk = min(floor((ii - 1)/s.n_block) + 1, nb); add = @(x) accumarray(blk, x .* v, [nb 1]);
                bi = add(sum(Ui(ii,:), 2)); bj = add(sum(Uj(jj,:), 2)); bij = add(sum(Ui(ii,:) & Uj(jj,:), 2)); bn = add(ones(size(ii)));
                kappa = @(id) sum(bij(id)) * nc * sum(bn(id)) / max(sum(bi(id)) * sum(bj(id)), eps) - 1;
                R.KL(ir,q,ip,il) = kappa(1:nb);
                if L == 0 || abs(L) == 1000
                    kb = zeros(s.n_boot, 1);
                    for r = 1:s.n_boot, kb(r) = kappa(randi(nb, nb, 1)); end
                    kb = sort(kb); R.KLlo(ir,q,ip,il) = kb(max(1, round(0.025*s.n_boot))); R.KLhi(ir,q,ip,il) = kb(round(0.975*s.n_boot));
                end
            end
        end
    end

    % (b) block rates of the valid pulses
    m = floor(nnz(valid)/s.n_rate);
    for ip = 1:np
        X = zeros(m, 3);
        for n = 1:3
            rate = sum(U{n,ip}(valid,:), 2) / nc / p_list(ip); h = floor(numel(rate)/2);
            X(:,n) = mean(reshape(rate(1:m*s.n_rate), s.n_rate, m), 1).';
            if p_list(ip) == 1e-3
                xs = sort(X(:,n)); R.B(ir,n) = xs(ceil(0.95*m)) / max(median(xs), eps); R.DH(ir,n) = mean(rate(h+1:end)) / mean(rate(1:h));
            end
        end
        c = corrcoef(log10(max(X, 0.1)));
        for q = 1:3, R.RB(ir,q,ip) = c(cfg.pairs(q,1), cfg.pairs(q,2)); end
    end
    fprintf('%s  kappa12 at lag 0: %.2f (1e-2), %.2f (1e-3) | B = %.1f %.1f %.1f | D_H = %.2f %.2f %.2f (%.0f s)\n', ...
            name, R.KL(ir,1,1,s.lags == 0), R.KL(ir,1,2,s.lags == 0), R.B(ir,:), R.DH(ir,:), toc(t0));
    checkpoint_save(cfg, tag, key, R, ir);
end
R.lags = s.lags; R.p_list = p_list; R.records = cfg.records(cfg.run_list);
save_results(cfg, 'temporal_analysis.mat', R);
end
