function step7_np_bound(cfg)
%STEP7_NP_BOUND  Upper bound of the P_D attainable under the Neyman-Pearson criterion (Sections 3.3, 4.3; Figure 7b).
%   The probabilities m0 and m1 of the 8 decision vectors are counted on the test half itself for every threshold
%   triple of the grid of step 4. The bound at a given P_FA is the largest P_D of the randomised NP rule over all
%   triples. It is evaluated at the actual global P_FA of each scheme of step 4, so that the difference between the
%   bound and the measured P_D is not affected by a deviation of P_FA from alpha0. The bound holds for the
%   CA-CFAR nodes, one-bit decisions and threshold grid of the paper. Step 4 is not computed again: its output is
%   read from results/rerun or, if it is not there, from results/paper.
%   Output : np_bound.mat (Figure 7b); schemes in the order of step 4
%     PDbound  [record x scheme x alpha0]  bound at the actual global P_FA of the scheme
%     PDbound0 [record x alpha0]           bound at P_FA = alpha0
%     PFact, PDact [record x scheme x alpha0]  copied from fusion_design.mat
%   The targets injected here are independent of those of step 4: the difference PDbound - PDact can be slightly
%   negative (Monte Carlo error of the order of 0.001).
fprintf('\n=== Step 7: NP upper bound of P_D ===\n');
f = cfg.fusion; d = load_result(cfg, 'fusion_design.mat', 'rerun');
if ~isequal(size(d.alpha0), size(f.alpha0)) || max(abs(d.alpha0./f.alpha0 - 1)) > 1e-9 || ...
   ~isequal(size(d.p_grid), size(f.p_grid)) || max(abs(d.p_grid./f.p_grid - 1)) > 1e-9 || ~isequal(d.SCNR_dB, f.SCNR_dB)
    error('fusion_design.mat was computed with other settings: run Run_Paper(''fusion'') first.');
end
eta = nominal_threshold(f.p_grid, 'CA', cfg); snr = 10.^(f.SCNR_dB/10); nr = numel(cfg.run_list); na = numel(f.alpha0);
R.PDbound = nan(nr, 5, na); R.PDbound0 = nan(nr, na); R.PFact = R.PDbound; R.PDact = R.PDbound;
rng(cfg.bound.seed);
for ir = 1:nr
    name = cfg.records{cfg.run_list(ir)}; row = find(strcmp(d.records, name));
    if isempty(row), error('Record %s is not in fusion_design.mat: run Run_Paper(''fusion'') first.', name); end
    [P, valid] = load_record(cfg, name); if isempty(P), continue; end
    tag = sprintf('bound_%02d_%s', ir, name); key = checkpoint_key(cfg, {'fusion', 'bound'}, P, valid, true);
    key.fusion_result = [reshape(d.PFact(row,:,:), 1, []), reshape(d.PDact(row,:,:), 1, [])];
    [R, found] = checkpoint_load(cfg, tag, key, R, ir); if found, continue; end
    t0 = tic; pulses = find(valid); test = pulses(floor(numel(pulses)/2)+1:end);          % test half of step 4
    h = min(cellfun(@(X) floor((size(X,2)-1)/2), P)) - cfg.W;
    [T0, T1] = statistics_with_target(P, test, h, snr, cfg); clear P
    m0 = counting_table(T0, eta); m1 = counting_table(T1, eta); clear T0 T1
    R.PFact(ir,:,:) = d.PFact(row,:,:); R.PDact(ir,:,:) = d.PDact(row,:,:);
    [m0, m1] = sort_by_ratio(m0, m1);
    for ia = 1:na
        R.PDbound0(ir,ia) = largest_pd(m0, m1, f.alpha0(ia));
        for im = 1:5, R.PDbound(ir,im,ia) = largest_pd(m0, m1, R.PFact(ir,im,ia)); end
    end
    fprintf('%s  bound - P_D of the proposed design:%s (%.0f s)\n', name, ...
            sprintf(' %.4f', R.PDbound(ir,5,:) - R.PDact(ir,5,:)), toc(t0));
    checkpoint_save(cfg, tag, key, R, ir);
end
R.alpha0 = f.alpha0; R.schemes = d.schemes; R.records = cfg.records(cfg.run_list);
save_results(cfg, 'np_bound.mat', R);
end

% ============================== local functions ==============================
function [a, b] = sort_by_ratio(m0, m1)
% Order the decision vectors of each threshold triple (row) by decreasing likelihood ratio m1/m0
lr = m1 ./ max(m0, 1e-300); lr(m0 <= 0 & m1 > 0) = Inf; [~, order] = sort(lr, 2, 'descend');
i = sub2ind(size(m0), repmat((1:size(m0,1)).', 1, size(m0,2)), order); a = m0(i); b = m1(i);
end

function pd = largest_pd(a, b, alpha)
% Largest P_D over the triples of the randomised NP rule with P_FA = alpha (columns ordered by likelihood ratio)
used = cumsum(a, 2) - a;                                       % P_FA spent before each decision vector
phi = min(max((alpha - used) ./ max(a, 1e-300), 0), 1); phi(a <= 0) = used(a <= 0) <= alpha;
pd = max(sum(phi .* b, 2));
end
