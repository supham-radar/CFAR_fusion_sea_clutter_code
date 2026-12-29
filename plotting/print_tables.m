function print_tables(cfg, source)
%PRINT_TABLES  Tables 3-6 of the paper and the main numbers of Sections 3.2, 4.2 and 4.4.
%   source : 'paper' or 'rerun'. The text is also written to results/<source>/tables.txt.
if strcmp(source, 'paper'), folder = cfg.paper_dir; else, folder = cfg.results_dir; end
if ~exist(folder, 'dir'), mkdir(folder); end
ca  = load_result(cfg, 'node_prediction_CA.mat', source);
os  = load_result(cfg, 'node_prediction_OS.mat', source);
sp  = load_result(cfg, 'speckle_correlation.mat', source);
mc  = load_result(cfg, 'model_comparison.mat', source);
fu  = load_result(cfg, 'fusion_design.mat', source);
te  = load_result(cfg, 'temporal_analysis.mat', source);
sim = load_result(cfg, 'figure5_curves.mat', source);
txt = [table3(ca, sp, sim), table4(ca, os), table5(ca, mc), table6(fu), bound(load_result(cfg, 'np_bound.mat', source)), temporal(ca, te)];
fprintf('%s', txt);
fid = fopen(fullfile(folder, 'tables.txt'), 'w'); fprintf(fid, '%s', txt); fclose(fid);
end

% ------------------------------------------------------------------------------------------ tables
function t = table3(d, s, sim)
r = d.RHAT; W2 = size(r, 3);
name = {'std of log texture', 'r(1)', 'r(2)', 'smallest d with r(d) < 0.5', ...
        sprintf('minimum of r(d), d <= %d', W2), 'rho_sp(1) per node'};
t = sprintf('\nTable 3. Estimated parameters: median (minimum to maximum) over the records\n');
t = [t, sprintf('%28s%26s%26s%26s\n', '', 'N1', 'N2', 'N3')];
for k = 1:6
    t = [t, sprintf('%-28s', name{k})]; %#ok<*AGROW>
    for n = 1:3
        rn = reshape(r(:,n,:), [], W2); f = '%.2f';
        switch k
            case 1, x = d.SDLOG(:,n);
            case 2, x = rn(:,1);
            case 3, x = rn(:,2);
            case 4, [~, x] = max(rn < 0.5, [], 2); f = '%.0f';
            case 5, x = min(rn, [], 2);
            case 6, x = s.RSP(:,n,1);
        end
        t = [t, sprintf('%26s', spread(x, f))];
    end
    t = [t, newline];
end
c = d.CC(:,2:3);
t = [t, sprintf('c12: %s;  c13, c23 in [%.2f, %.2f]\n', spread(d.CC(:,1), '%.2f'), min(c(:)), max(c(:)))];
t = [t, sprintf('Pooled speckle: rho_sp(1) = %.2f, rho_sp(2) = %.2f\n', s.rho_sp_pooled)];
i = isinf(sim.L); t = [t, 'Texture constant over the window (Section 3.2), actual / nominal P_FA:'];
for p = [1e-2 1e-3 1e-4], t = [t, sprintf('  %.2f at %.0e', sim.pf(i, abs(sim.p/p - 1) < 1e-6), p)]; end
t = [t, newline];
end

function t = table4(ca, os)
t = sprintf('\nTable 4. Node-level prediction errors, median / maximum (decades)\n');
t = [t, sprintf('%26s%6s%18s%18s%8s\n', '', 'level', 'CA', 'OS (q = 14)', 'CI95')];
name = {'Local P_FA', '1+kappa12, nominal', '1+kappa12, oracle'}; key = {'PF', 'KN', 'KO'}; level = {'1e-2', '1e-3'};
for k = 1:3
    for ip = 1:2
        get = @(d, suffix) select(d.([key{k} suffix]), ip, k > 1);
        a = decades(get(ca, 'p'), get(ca, 'm')); b = decades(get(os, 'p'), get(os, 'm'));
        lo = get(ca, 'lo'); hi = get(ca, 'hi'); ok = lo > 0;
        t = [t, sprintf('%-26s%6s%18s%18s%8.3f\n', name{k}, level{ip}, sprintf('%.3f / %.3f', median(a), max(a)), ...
                        sprintf('%.3f / %.3f', median(b), max(b)), median(log10(hi(ok)./lo(ok))))];
    end
end
end

function x = select(X, ip, pair)
% Local P_FA of the three nodes, or 1+kappa of the pair N1-N2, at one level
if pair, x = 1 + X(:,1,ip); else, x = reshape(X(:,:,ip), [], 1); end
end

function t = table5(ref, d)
if ~isequal(ref.records(:), d.records(:))
    t = sprintf('\nTable 5 skipped: stages ''node'' and ''models'' cover different records\n'); return
end
t = sprintf('\nTable 5. Median prediction error of the models, CA-CFAR (decades)\n');
t = [t, sprintf('%16s%12s%12s%12s%12s%13s\n', '', 'P_FA 1e-2', 'P_FA 1e-3', 'nom. 1e-2', 'nom. 1e-3', 'oracle 1e-3')];
name = {'Independent', 'Abraham + CA', 't copula', 'Proposed'};
for m = 1:4
    v = {decades(d.PFq(:,:,1,m), ref.PFm(:,:,1)), decades(d.PFq(:,:,2,m), ref.PFm(:,:,2)), ...
         decades(1+d.KNq(:,1,1,m), 1+ref.KNm(:,1,1)), decades(1+d.KNq(:,1,2,m), 1+ref.KNm(:,1,2)), ...
         decades(1+d.KOq(:,1,2,m), 1+ref.KOm(:,1,2))};
    c = cell(1, 5);
    for k = 1:5, if isempty(v{k}), c{k} = '--'; else, c{k} = sprintf('%.3f', median(v{k})); end, end
    t = [t, sprintf('%-16s%12s%12s%12s%12s%13s\n', name{m}, c{:})];
end
end

function t = table6(d)
na = numel(d.alpha0); ratio = d.PFact ./ reshape(d.alpha0, 1, 1, []);
t = sprintf('\nTable 6. Actual global P_FA / alpha0 on the test half: median (IQR of log10, decades)\n');
t = [t, sprintf('%16s', ''), sprintf('%14.2e', d.alpha0), sprintf('%10s\n', 'mean IQR')];
name = {'Independent', 'Abraham + CA', 't copula', 'Direct counting', 'Proposed'};
for m = 1:5
    t = [t, sprintf('%-16s', name{m})]; iqr10 = zeros(1, na);
    for a = 1:na
        x = ratio(:,m,a); iqr10(a) = diff(quantile_linear(log10(x), [0.25 0.75]));
        t = [t, sprintf('%14s', sprintf('%.2f (%.2f)', median(x), iqr10(a)))];
    end
    t = [t, sprintf('%10.2f\n', mean(iqr10))];
end
x = ratio(:,5,:);
t = [t, sprintf('Proposed design: above 2 in %d, below 0.5 in %d of the %d (record, alpha0) pairs\n', sum(x(:) > 2), sum(x(:) < 0.5), numel(x))];
end

function t = bound(d)
gap = d.PDbound - d.PDact;                                   % [record x scheme x alpha0]
t = sprintf('\nSection 4.3, Figure 7b. NP upper bound minus measured P_D at the same actual global P_FA: median over the records\n');
t = [t, sprintf('%16s', ''), sprintf('%14.2e', d.alpha0), sprintf('%10s%14s\n', 'maximum', 'above 0.02')];
name = {'Independent', 'Abraham + CA', 't copula', 'Direct counting', 'Proposed'};
for m = 1:5
    x = reshape(gap(:,m,:), size(gap, 1), []);
    t = [t, sprintf('%-16s', name{m}), sprintf('%14.4f', median(x, 1)), sprintf('%10.3f%14s\n', max(x(:)), sprintf('%d/%d', sum(x(:) > 0.02), numel(x)))];
end
t = [t, sprintf('%-16s', 'Bound at alpha0'), sprintf('%14.3f', median(d.PDbound0, 1)), newline];
end

function t = temporal(node, d)
if ~isequal(node.records(:), d.records(:)) || numel(d.records) < 3
    t = sprintf('\nSections 4.2 and 4.4 skipped: stages ''node'' and ''temporal'' must cover the same records (at least 3)\n'); return
end
i0 = find(d.lags == 0); nr = numel(d.records);
k0 = d.KL(:,1,1,i0);                                         % kappa_12 at lag 0, level 1e-2
t = sprintf('\nSections 4.2 and 4.4\n');
t = [t, sprintf('kappa12(0) above zero (95%% CI) in %d/%d records at 1e-3\n', sum(d.KLlo(:,1,2,i0) > 0), nr)];
t = [t, sprintf('median kappa12(lag)/kappa12(0) at 1e-3, by lag in ms:\n')]; part = {};
for il = find(ismember(abs(d.lags(:).'), [0 10 200 500 1000 2000 5000]))
    part{end+1} = sprintf('%d: %.2f', d.lags(il), median(d.KL(:,1,2,il)./d.KL(:,1,2,i0)));
end
t = [t, '  ', strjoin(part, '  '), newline];
rb = d.RB(:,1,1);
t = [t, sprintf('block-rate correlation N1-N2 at 1e-2: median %.2f, Spearman with kappa12 %.2f\n', median(rb), spearman(rb, k0))];
t = [t, sprintf('Spearman of c12 with kappa12 at 1e-2: %.2f\n', spearman(node.CC(:,1), k0))];
[~, order] = sort(d.B(:), 'descend'); [r, n] = ind2sub(size(d.B), order(1:2));
t = [t, sprintf('largest burstiness B: %.2f (%s, N%d), %.2f (%s, N%d);  D_H there: %.2f\n', ...
     d.B(r(1),n(1)), d.records{r(1)}, n(1), d.B(r(2),n(2)), d.records{r(2)}, n(2), d.DH(r(1),n(1)))];
end

% ----------------------------------------------------------------------------------------- helpers
function s = spread(x, f)
s = sprintf([f ' (' f ' to ' f ')'], median(x(:)), min(x(:)), max(x(:)));
end

function e = decades(p, m)
% |log10(predicted/measured)| over the finite entries
e = abs(log10(p(:)./m(:))); e = e(isfinite(e));
end

function rho = spearman(x, y)
% Rank correlation of two samples without ties
[~, i] = sort(x); [~, j] = sort(y); n = numel(x); rx(i) = 1:n; ry(j) = 1:n;
rho = 1 - 6*sum((rx - ry).^2)/(n*(n^2 - 1));
end
