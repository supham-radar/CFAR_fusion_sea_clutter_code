function print_tables(cfg, source)
%PRINT_TABLES  Tables 3-7 of the paper and the main numbers of Sections 3.2 and 4.2 to 4.4.
%   source : 'paper' or 'rerun'. The text is also written to results/<source>/tables.txt.
if strcmp(source, 'paper'), folder = cfg.paper_dir; else, folder = cfg.results_dir; end
if ~exist(folder, 'dir'), mkdir(folder); end
ca  = load_result(cfg, 'node_prediction_CA.mat', source);
os  = load_result(cfg, 'node_prediction_OS.mat', source);
sp  = load_result(cfg, 'speckle_correlation.mat', source);
mc  = load_result(cfg, 'model_comparison.mat', source);
fu  = load_result(cfg, 'fusion_design.mat', source);
te  = load_result(cfg, 'temporal_analysis.mat', source);
dc  = load_result(cfg, 'detection_curves.mat', source);
low = load_result(cfg, 'low_level_check.mat', source);
sim = load_result(cfg, 'figure5_curves.mat', source);
txt = [table3(ca, sp, sim), table4(ca, os), table5(ca, mc), table6(fu), table7(fu), detection(dc), temporal(ca, te), low_level(low)];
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
x = abs(log10(ratio)); closer = x(:,5,:) < x(:,1,:); x = ratio(:,5,:);
t = [t, sprintf('Proposed design: above 2 in %d, below 0.5 in %d of the %d (record, alpha0) cases; closer to alpha0 than Independent in %d\n', ...
                sum(x(:) > 2), sum(x(:) < 0.5), numel(x), sum(closer(:)))];
end

function t = table7(d)
ratio = d.PFact ./ reshape(d.alpha0, 1, 1, []); short = d.PDbound - d.PDact; na = numel(d.alpha0);      % [record x scheme x alpha0]
t = sprintf('\nTable 7. Comparison of the fusion schemes; P_D shortfall = NP upper bound minus measured P_D at the same actual P_FA\n');
t = [t, sprintf('%16s%16s%18s   %s', '', 'within 0.5-2', 'largest median', 'median shortfall at each alpha0'), newline];
name = {'Independent', 'Abraham + CA', 't copula', 'Direct counting', 'Proposed'};
for m = 1:5
    x = ratio(:,m,:); g = reshape(median(short(:,m,:), 1), 1, na);
    t = [t, sprintf('%-16s%16s%18.3f   ', name{m}, sprintf('%d/%d', sum(x(:) >= 0.5 & x(:) <= 2), numel(x)), max(g)), sprintf('%8.4f', g), newline];
end
end

function t = detection(d)
na = numel(d.alpha0); i0 = find(d.SCNR_dB == 10); gap = d.PDs - d.PDm;                                % [record x alpha0 x SCNR]
t = sprintf('\nSection 4.3, Figure 8a. Proposed design, measured minus predicted P_D\n');
t = [t, sprintf('%34s', ''), sprintf('%12.2e', d.alpha0), newline];
if ~isempty(i0)
    x = gap(:,:,i0); t = [t, sprintf('%-34s', 'median at 10 dB'), sprintf('%12.3f', median(x, 1)), sprintf('   largest %.3f\n', max(abs(x(:))))];
end
[~, k] = max(abs(reshape(median(gap, 1), na, [])), [], 2); x = zeros(1, na); for a = 1:na, x(a) = median(gap(:,a,k(a))); end
t = [t, sprintf('%-34s', 'median of largest size, any SCNR'), sprintf('%12.3f', x), newline];
t = [t, sprintf('Figure 8b. Median P_D at the same actual global P_FA\n%16s', '')]; i = 1:4:numel(d.P_FA); t = [t, sprintf('%12.2e', d.P_FA(i)), newline];
name = {'Independent', 'Abraham + CA', 't copula', 'Direct counting', 'Proposed', 'NP upper bound'};
for m = 1:6
    if m < 6, x = reshape(d.PDc(:,m,i), [], numel(i)); else, x = d.PDb(:,i); end
    t = [t, sprintf('%-16s', name{m}), sprintf('%12.3f', median(x, 1)), newline];
end
end

function t = low_level(d)
t = sprintf('\nSection 4.4. Predicted / measured local P_FA where the measured one is %.0e (Monte Carlo standard error)\n', d.p);
for r = 1:numel(d.records)
    t = [t, sprintf('%-8s', d.records{r})]; for n = 1:3, t = [t, sprintf('   N%d %7.3f (%.3f)', n, d.RATIO(r,n), d.SE(r,n))]; end, t = [t, newline];
end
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
