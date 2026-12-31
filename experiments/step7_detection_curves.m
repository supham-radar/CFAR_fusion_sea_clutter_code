function step7_detection_curves(cfg, source)
%STEP7_DETECTION_CURVES  P_D against SCNR and against the actual global P_FA (Figure 8). No NetRAD data needed.
%   Uses fusion_tables.mat and fusion_design.mat of step 4; source = 'paper' or 'rerun' (see LOAD_RESULT).
%   Both files must come from the same run of step 4; this is verified first (CHECK_SAME_RUN below).
%   (a) The rule of the proposed design is kept as designed; only the SCNR of the targets changes. The prediction uses
%       cfg.fusion.n_mc model samples at the design SCNR and cfg.fusion.n_sweep at the others (8e5 and 8e4 in the paper).
%   (b) Each scheme is redesigned at the levels cfg.curve.alpha. Where its measured P_FA first passes the wanted value,
%       the design level is bisected; the two rules at the ends of the last interval are mixed at random, so that the
%       measured P_FA is equal to the wanted value. The measured P_D is not used in this selection.
%   Output : detection_curves.mat
%     PDm   [record x alpha0 x SCNR]  P_D predicted by the proposed model;  PDs: P_D measured on the test half
%     PDc   [record x scheme x P_FA]  measured P_D at the actual global P_FA in the vector P_FA
%     JUMP  [record x scheme x P_FA]  difference in P_FA between the two mixed rules, divided by P_FA
%     PDb   [record x P_FA]           NP upper bound (NP_UPPER_BOUND)
fprintf('\n=== Step 7: detection curves ===\n');
t = load_result(cfg, 'fusion_tables.mat', source); d = load_result(cfg, 'fusion_design.mat', source);
check_same_run(t, d);
c = cfg.curve; nr = numel(t.records); ns = numel(t.sweep_dB); na = numel(d.alpha0); nx = numel(c.P_FA); ng = numel(t.p_grid);
i0 = find(abs(t.sweep_dB - d.SCNR_dB(1)) < 1e-9); alpha = sort(c.alpha);
R.PDm = nan(nr, na, ns); R.PDs = R.PDm; R.PDc = nan(nr, 5, nx); R.JUMP = R.PDc; R.PDb = nan(nr, nx);
for ir = 1:nr
    q = t.TAB{ir}; m0 = unpack_table(q.m0); m1 = unpack_table(q.m1{i0}); R.PDb(ir,:) = np_upper_bound(m0, m1, c.P_FA);

    % (a) proposed design: threshold triple and rule found by step 4
    M0 = unpack_table(q.M0{5}); M1 = unpack_table(q.M1{5}); row = zeros(1, na); phi = zeros(na, 8);
    for k = 1:na
        i = reshape(d.IDX(ir,5,k,:), 1, 3); row(k) = i(1) + ng*(i(2)-1) + ng^2*(i(3)-1);
        phi(k,:) = np_rule(M0(row(k),:), M1(row(k),:), d.alpha0(k));
    end
    for s = 1:ns
        Mp = unpack_table(q.MC{s}); if s == i0, Mp = M1; end             % design SCNR: all the samples of the design
        Mt = unpack_table(q.m1{s});
        R.PDm(ir,:,s) = sum(phi .* Mp(row,:), 2); R.PDs(ir,:,s) = sum(phi .* Mt(row,:), 2);
    end

    % (b) the five schemes at the same actual P_FA
    for m = 1:5
        T = sort_vectors(unpack_table(q.M0{m}), unpack_table(q.M1{m})); pf = zeros(size(alpha)); pd = pf;
        for k = 1:numel(alpha), [pf(k), pd(k)] = design(T, alpha(k), m0, m1); end
        for k = 1:nx
            x = c.P_FA(k); j = find(pf(1:end-1) <= x & pf(2:end) >= x, 1); if isempty(j), continue; end
            a = alpha([j j+1]); f = pf([j j+1]); p = pd([j j+1]);
            for it = 1:c.n_bisect
                mid = sqrt(a(1)*a(2)); [f_mid, p_mid] = design(T, mid, m0, m1);
                e = 1 + (f_mid > x); a(e) = mid; f(e) = f_mid; p(e) = p_mid;
            end
            w = 0; if f(2) > f(1), w = (x - f(1))/(f(2) - f(1)); end
            R.PDc(ir,m,k) = (1-w)*p(1) + w*p(2); R.JUMP(ir,m,k) = (f(2) - f(1))/x;
        end
    end
    fprintf('%s  P_D at P_FA = %.0e: independent %.3f, Abraham + CA %.3f, t copula %.3f, counting %.3f, proposed %.3f | bound %.3f\n', ...
            t.records{ir}, c.P_FA(ceil(nx/2)), R.PDc(ir,:,ceil(nx/2)), R.PDb(ir,ceil(nx/2)));
end
R.P_FA = c.P_FA; R.alpha0 = d.alpha0; R.SCNR_dB = t.sweep_dB; R.schemes = t.schemes; R.records = t.records;
save_results(cfg, 'detection_curves.mat', R);
end

% ============================== local functions ==============================
function check_same_run(t, d)
% Stop if the two files come from different runs: the rules of all the schemes are rebuilt from the tables, and their
% predicted P_D and measured P_FA and P_D must be the values stored in fusion_design.mat, up to rounding.
same = isequal(t.records(:), d.records(:)) && isequal(size(t.p_grid), size(d.p_grid)) && max(abs(t.p_grid(:) - d.p_grid(:))) < 1e-12;
i0 = find(abs(t.sweep_dB - d.SCNR_dB(1)) < 1e-9); same = same && numel(i0) == 1; ng = numel(t.p_grid); ir = 0;
while same && ir < numel(t.records)
    ir = ir + 1; q = t.TAB{ir}; m0 = unpack_table(q.m0); m1 = unpack_table(q.m1{i0});
    for m = 1:5
        M0 = unpack_table(q.M0{m}); M1 = unpack_table(q.M1{m});
        for k = 1:numel(d.alpha0)
            i = reshape(d.IDX(ir,m,k,:), 1, 3); row = i(1) + ng*(i(2)-1) + ng^2*(i(3)-1);
            [phi, pd] = np_rule(M0(row,:), M1(row,:), d.alpha0(k));
            gap = [pd - d.PDdes(ir,m,k), phi*m0(row,:).' - d.PFact(ir,m,k), phi*m1(row,:).' - d.PDact(ir,m,k)];
            same = same && all(abs(gap) < 1e-9);
        end
    end
end
if ~same
    error('CFAR:differentRuns', ['fusion_tables.mat and fusion_design.mat come from different runs of step 4. ' ...
          'Use the two files of one run, or run Run_Paper(''fusion'') again.']);
end
end

function T = sort_vectors(M0, M1)
% Decision vectors in order of decreasing likelihood ratio, once for all the threshold triples
lr = M1 ./ max(M0, 1e-300); lr(M0 <= 0 & M1 > 0) = Inf; [~, order] = sort(lr, 2, 'descend');
T.i = sub2ind(size(M0), repmat((1:size(M0,1)).', 1, 8), order); T.a = M0(T.i); T.b = M1(T.i); T.used = cumsum(T.a, 2) - T.a;
end

function [pf, pd] = design(T, alpha, m0, m1)
% NP design at level alpha (all triples at once); P_FA and P_D measured on the test half
phi = min(max((alpha - T.used) ./ max(T.a, 1e-300), 0), 1); z = T.a <= 0; phi(z) = T.used(z) <= alpha;
[~, t] = max(sum(phi .* T.b, 2)); pf = sum(phi(t,:) .* m0(T.i(t,:))); pd = sum(phi(t,:) .* m1(T.i(t,:)));
end
