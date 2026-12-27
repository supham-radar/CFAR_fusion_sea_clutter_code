function step4_fusion_design(cfg)
%STEP4_FUSION_DESIGN  Neyman-Pearson fusion of the three CA-CFAR decisions (Sections 2.5, 4.3).
%   Each scheme is designed on the first half of the valid pulses of a record and evaluated on the second.
%   For each scheme, m0 and m1 are the probabilities of the 8 decision vectors under H0 and H1 for
%   every threshold triple of the grid; the triple and the randomised rule maximise P_D subject to
%   P_FA <= alpha0. Schemes, in the order of Table 6:
%     1 Independent (estimated marginals)   2 Abraham + CA   3 t copula   4 Direct counting   5 Proposed
%   Output : fusion_design.mat (Table 6, Figure 7)
%     PFact, PDact [record x scheme x alpha0]  P_FA and P_D measured on the test half
%     PDdes        [record x scheme x alpha0]  P_D predicted at the design stage
%     IDX          [record x scheme x alpha0 x node]  selected index in p_grid
%     CC [record x pair] c_ij on the fitting half;  CPD [record x 3] c'_ij = c_ij/[S_i S_j]_00
%     COPT [record x (H0,H1) x 4] t copula: rho12, rho13, rho23, degrees of freedom
%     SPLIT [record x 2] number of pulses for fitting and testing
fprintf('\n=== Step 4: fusion design ===\n');
f = cfg.fusion; M = cfg.M; Rsp = speckle_matrix(cfg);
eta = nominal_threshold(f.p_grid, 'CA', cfg); ng = numel(eta); na = numel(f.alpha0);
snr = 10.^(f.SCNR_dB/10); nr = numel(cfg.run_list);
schemes = {'Independent (estimated marginals)', 'Abraham + CA', 't copula', 'Direct counting', 'Proposed'};
R.PFact = nan(nr, 5, na); R.PDact = R.PFact; R.PDdes = R.PFact; R.IDX = nan(nr, 5, na, 3);     % first dimension = record
R.CC = nan(nr, 3); R.CPD = nan(nr, 3); R.COPT = nan(nr, 2, 4); R.SPLIT = nan(nr, 2);
rng(f.seed); zA = randn(f.n_map, 1); zB = randn(f.n_map, 1);

for ir = 1:nr
    name = cfg.records{cfg.run_list(ir)};
    [P, valid] = load_record(cfg, name); if isempty(P), continue; end
    tag = sprintf('fusion_%02d_%s', ir, name); key = checkpoint_key(cfg, {'fusion'}, P, valid, true);
    [R, found] = checkpoint_load(cfg, tag, key, R, ir); if found, continue; end
    t0 = tic; pulses = find(valid); nfit = floor(numel(pulses)/2);
    fit = pulses(1:nfit); test = pulses(nfit+1:end); R.SPLIT(ir,:) = [numel(fit), numel(test)];

    % --- model of the three nodes on the fitting half ---
    mdl = cell(1,3); logtex = cell(1,3);
    for n = 1:3, [mdl{n}, logtex{n}] = fit_node_model(max(P{n}(fit,:), realmin), cfg, zA, zB); end
    C = eye(3);
    for q = 1:3
        i = cfg.pairs(q,1); j = cfg.pairs(q,2);
        C(i,j) = estimate_coupling(logtex{i}, logtex{j}, mdl{i}, mdl{j}, f.r_grid, zA, zB); C(j,i) = C(i,j); R.CC(ir,q) = C(i,j);
    end
    clear logtex
    M0 = cell(1,5); M1 = cell(1,5);                       % probabilities of the decision vectors, per scheme

    % --- Proposed, and Independent with the same marginals ---
    [M0([5 1]), M1([5 1]), R.CPD(ir,:)] = model_tables(mdl, C, Rsp, eta, snr, cfg);

    % --- Abraham + CA: common field, texture and speckle independent in range, marginals of the proposed model ---
    [t0A, t1A] = model_tables(mdl, [], eye(M+1), eta, snr, cfg); M0(2) = t0A(1); M1(2) = t1A(1);

    % --- CFAR statistics without (T0, R0) and with injected target (T1, R1): test half, then fitting half ---
    h = min(cellfun(@(X) floor((size(X,2)-1)/2), P)) - cfg.W;
    [R0, R1] = statistics_with_target(P, test, h, snr, cfg);
    [T0, T1] = statistics_with_target(P, fit, h, snr, cfg); clear P

    % --- t copula on the CFAR statistics, and direct counting, both from the fitting half ---
    [M0{3}, R.COPT(ir,1,:)] = t_copula_table(T0, eta, cfg.copula_thin);
    [M1{3}, R.COPT(ir,2,:)] = t_copula_table(T1, eta, cfg.copula_thin);
    M0{4} = counting_table(T0, eta); M1{4} = counting_table(T1, eta); clear T0 T1

    % --- design (exhaustive search) and evaluation on the test half ---
    for ia = 1:na
        for im = 1:5
            best = -1;
            for t = 1:ng^3
                [phi, pd] = np_rule(M0{im}(t,:), M1{im}(t,:), f.alpha0(ia));
                if pd > best, best = pd; tbest = t; phibest = phi; end
            end
            [i1, i2, i3] = ind2sub([ng ng ng], tbest); R.IDX(ir,im,ia,:) = [i1 i2 i3]; R.PDdes(ir,im,ia) = best;
            R.PFact(ir,im,ia) = phibest * vector_frequencies(R0, eta([i1 i2 i3]));
            R.PDact(ir,im,ia) = phibest * vector_frequencies(R1, eta([i1 i2 i3]));
        end
    end
    clear R0 R1
    fprintf('%s  c12 = %.2f | P_FA/alpha0 at %.0e: independent %.2f, Abraham + CA %.2f, t copula %.2f, counting %.2f, proposed %.2f (%.0f s)\n', ...
            name, R.CC(ir,1), f.alpha0(1), R.PFact(ir,:,1)/f.alpha0(1), toc(t0));
    checkpoint_save(cfg, tag, key, R, ir);
end
R.alpha0 = f.alpha0; R.p_grid = f.p_grid; R.SCNR_dB = f.SCNR_dB; R.schemes = schemes; R.records = cfg.records(cfg.run_list);
save_results(cfg, 'fusion_design.mat', R);
end

% ============================== local functions ==============================
function U = decision_vectors()
% the 8 decision vectors, one per row; column n = decision of node n
U = dec2bin(0:7) - '0';
end

function [M0, M1, cp] = model_tables(mdl, C, Rsp, eta, snr, cfg)
% Probabilities of the decision vectors under H0 and H1 from cfg.fusion.n_mc texture samples, computed in
% batches of cfg.fusion.n_batch samples to limit the memory. C = [] : one latent field common to the nodes,
% white in range. M0{1}, M1{1}: dependent nodes; M0{2}, M1{2}: independent nodes with the same marginals.
f = cfg.fusion; size_b = diff(unique([0:f.n_batch:f.n_mc, f.n_mc])); cp = nan(1,3);
M0 = {0, []}; M1 = {0, []}; m0 = {0, 0, 0}; m1 = {0, 0, 0};
for K = size_b
    if isempty(C), g = randn(K, cfg.Dw); g = {g, g, g}; else, [g, cp] = latent_fields(K, mdl, C, cfg.W); end
    [P0, P1] = alarm_table(g, mdl, Rsp, eta, snr, cfg); w = K/f.n_mc;
    M0{1} = M0{1} + w*vector_table(P0); M1{1} = M1{1} + w*vector_table(P1);
    for n = 1:3, m0{n} = m0{n} + w*mean(P0{n}, 1); m1{n} = m1{n} + w*mean(P1{n}, 1); end
end
M0{2} = vector_table(m0); M1{2} = vector_table(m1);
end

function [g, cp] = latent_fields(K, mdl, C, W)
% Latent Gaussian fields of the three nodes: range correlation R_n, same-cell coupling C.
% cp = [c'12 c'13 c'23]: correlation of the innovations before the validity correction.
Cp = eye(3); Dw = 2*W + 1;
for i = 1:3
    for j = 1:3
        if i ~= j, Cp(i,j) = C(i,j) / (mdl{i}.S(W+1,:) * mdl{j}.S(:,W+1)); end
    end
end
Cp = (Cp + Cp.')/2; cp = [Cp(1,2) Cp(1,3) Cp(2,3)];
Cp = max(min(Cp, 1), -1); [V, D] = eig(Cp); Cp = V*diag(max(diag(D), 1e-6))*V.';   % nearest valid matrix
d = sqrt(diag(Cp)); Cp = Cp ./ (d*d.');
E = randn(K*Dw, 3) * chol(Cp, 'lower').'; g = cell(1,3);
for n = 1:3, g{n} = reshape(E(:,n), K, Dw) * mdl{n}.S; end
end

function [P0, P1] = alarm_table(g, mdl, Rsp, eta, snr, cfg)
% P(alarm | texture) under H0 and H1: one matrix [samples x thresholds] per node
P0 = cell(1,3); P1 = cell(1,3);
for n = 1:3
    B = texture(g{n}, mdl{n});
    D0 = window_data(B, Rsp, 'CA', cfg); D1 = window_data(B, Rsp, 'CA', cfg, snr(n));
    for k = 1:numel(eta)
        P0{n}(:,k) = cond_pfa(D0, eta(k)); P1{n}(:,k) = cond_pfa(D1, eta(k));
    end
end
end

function Mh = vector_table(P)
% Probabilities of the 8 decision vectors for every threshold triple (i1 varies fastest), Eq. (7):
% average over the texture samples of the product of the conditional node probabilities.
U = decision_vectors(); ng = size(P{1}, 2); K = size(P{1}, 1); Mh = zeros(ng, ng, ng, 8);
for i1 = 1:ng
    for i2 = 1:ng
        p1 = P{1}(:,i1); p2 = P{2}(:,i2);
        for v = 1:8
            u = U(v,:);
            w = (u(1)*p1 + (1-u(1))*(1-p1)) .* (u(2)*p2 + (1-u(2))*(1-p2));
            if u(3), s = w.' * P{3}; else, s = w.' * (1 - P{3}); end
            Mh(i1,i2,:,v) = reshape(s / K, 1, 1, ng);
        end
    end
end
Mh = reshape(Mh, ng^3, 8);
end

function [phi, pd] = np_rule(m0, m1, alpha0)
% Randomised Neyman-Pearson rule on the 8 decision vectors: phi(v) = probability of deciding H1
lr = m1 ./ max(m0, 1e-300); lr(m0 <= 0 & m1 > 0) = Inf;
[~, order] = sort(lr, 'descend'); phi = zeros(1, 8); used = 0;
for v = order
    if used + m0(v) <= alpha0, phi(v) = 1; used = used + m0(v);
    else, phi(v) = (alpha0 - used) / m0(v); break; end
end
pd = sum(m1 .* phi);
end

function m = vector_frequencies(T, eta)
% Relative frequencies of the 8 decision vectors measured on the CFAR statistics T{1..3}
v = 1 + 4*(T{1} >= eta(1)) + 2*(T{2} >= eta(2)) + (T{3} >= eta(3));
m = accumarray(v(:), 1, [8 1]) / numel(v);
end

function [T0, T1] = statistics_with_target(P, ii, h, snr, cfg)
% CA-CFAR statistics on pulses ii: T0 = clutter only; T1 = Swerling I target added to the test cell,
% with mean power snr(n) x smoothed clutter power at that range
T0 = cell(1,3); T1 = cell(1,3); W = cfg.W; G = cfg.G;
for n = 1:3
    X = P{n}(ii,:); mu = mean(X, 1); nt = size(X, 1); centre = round(size(X,2)/2);
    k = (1:size(X,2)) - (size(X,2) + 1)/2;
    profile = exp(polyval(polyfit(k, log(max(mu, realmin)), 2), k)); profile = profile * mean(mu ./ profile);
    T0{n} = cfar_statistic(X, 'CA', cfg, h); T1{n} = zeros(size(T0{n}));
    for c = 1:2*h+1
        b = centre + c - h - 1; ref = [b-W:b-G-1, b+G+1:b+W];
        target = (randn(nt,1) + 1i*randn(nt,1)) / sqrt(2);
        clutter = sqrt(X(:,b)) .* exp(2i*pi*rand(nt,1));       % measured amplitude, uniform phase
        T1{n}(:,c) = abs(clutter + sqrt(snr(n)*profile(b)) * target).^2 ./ mean(X(:,ref), 2);
    end
end
end

function [Mh, par] = t_copula_table(T, eta, thin)
% Decision-vector probabilities from a trivariate t copula with empirical marginals
ng = numel(eta); pe = zeros(3, ng);
for n = 1:3, for k = 1:ng, pe(n,k) = mean(T{n}(:) >= eta(k)); end, end
[U, id] = copula_ranks(T, thin);
[R, nu] = copulafit('t', U(id,:), 'Method', 'ApproximateML'); par = [R(1,2) R(1,3) R(2,3) nu];
z = -tinv(pe, nu);                                        % accurate for small pe
[I1, I2, I3] = ndgrid(1:ng, 1:ng, 1:ng); I1 = I1(:); I2 = I2(:); I3 = I3(:);
Z = [z(1,I1).', z(2,I2).', z(3,I3).'];
p1 = pe(1,I1).'; p2 = pe(2,I2).'; p3 = pe(3,I3).';
q12 = upper_orthant_t(Z(:,[1 2]), R([1 2],[1 2]), nu); q13 = upper_orthant_t(Z(:,[1 3]), R([1 3],[1 3]), nu);
q23 = upper_orthant_t(Z(:,[2 3]), R([2 3],[2 3]), nu); q123 = upper_orthant_t(Z, R, nu);
Mh = [1-p1-p2-p3+q12+q13+q23-q123, p3-q13-q23+q123, p2-q12-q23+q123, q23-q123, ...
      p1-q12-q13+q123, q13-q123, q12-q123, q123];          % inclusion-exclusion, order of decision_vectors
Mh = max(Mh, 0);
end

function P = upper_orthant_t(X, R, nu)
% P(Z_1 > x_1, ..., Z_d > x_d) for a t vector, as a scale mixture of Gaussians: quadrature over y = log W,
% with W chi-square(nu)/nu. The density of y has a width of about sqrt(2/nu); the step follows this width,
% so that the relative error stays below 1e-8 for every nu.
P = zeros(size(X,1), 1); ok = all(isfinite(X), 2);
if ~any(ok), return; end
X = X(ok,:); d = size(X,2); Q = zeros(size(X,1), 1);
y = (-25:min(0.25, 0.5*sqrt(2/nu)):4).'; w = (nu/2)*y - (nu/2)*exp(y); w = exp(w - max(w)); w = w / sum(w);
for j = 1:numel(y)
    if w(j) < 1e-15, continue; end
    A = -X * exp(y(j)/2);
    if d == 3, pj = mvncdf(A, zeros(1,d), R, statset('TolFun', 1e-12)); else, pj = mvncdf(A, zeros(1,d), R); end
    Q = Q + w(j) * pj;
end
P(ok) = Q;
end

function Mh = counting_table(T, eta)
% Relative frequencies of the decision vectors for every threshold triple (eta increases or decreases)
ng = numel(eta); L = cell(1,3);
for n = 1:3
    x = T{n}(:); L{n} = zeros(size(x));
    for k = 1:ng, L{n} = L{n} + (x >= eta(k)); end         % number of thresholds exceeded
end
H = accumarray([L{1} L{2} L{3}] + 1, 1, [ng+1 ng+1 ng+1]) / numel(L{1});
rk = arrayfun(@(k) sum(eta <= eta(k)), 1:ng);              % x >= eta(k)  <=>  L >= rk(k)
U = decision_vectors(); Mh = zeros(ng, ng, ng, 8);
for i1 = 1:ng
    for i2 = 1:ng
        for i3 = 1:ng
            for v = 1:8
                Mh(i1,i2,i3,v) = sum(sum(sum(H(levels(U(v,1), rk(i1), ng), levels(U(v,2), rk(i2), ng), levels(U(v,3), rk(i3), ng)))));
            end
        end
    end
end
Mh = reshape(Mh, ng^3, 8);
end

function s = levels(u, t, ng)
if u, s = (t:ng) + 1; else, s = (0:t-1) + 1; end
end
