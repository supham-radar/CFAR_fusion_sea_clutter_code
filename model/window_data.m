function D = window_data(B, Rsp, detector, cfg, target)
%WINDOW_DATA  Pre-compute, for each texture sample, what is needed to evaluate P(alarm | texture).
%   B        : texture samples [n_mc x (2W+1)]
%   Rsp      : speckle correlation matrix from SPECKLE_MATRIX (identity for independent speckle)
%   detector : 'CA' or 'OS'
%   target   : Swerling I target power in the test cell (default 0, i.e. hypothesis H0; CA only)
%   The result is passed to COND_PFA; one eigendecomposition per sample then serves every threshold.
if nargin < 5, target = 0; end
idx = window_cells(cfg); n = numel(idx); ic = cfg.M/2 + 1; Kp = size(B, 1);
D.detector = detector; D.M = cfg.M; D.n = n;
if strcmp(detector, 'OS')
    % test-cell speckle given the reference speckle: complex Gaussian, mean w*g and variance v
    ir = [1:ic-1, ic+1:n]; g = Rsp(ir,ir) \ Rsp(ir,ic); D.v = max(1 - Rsp(ir,ic).'*g, 1e-6);
    Lr = chol(Rsp(ir,ir) + 1e-9*eye(n-1), 'lower'); Bref = B(:, idx(ir)); b0 = B(:, cfg.W+1);
    ns = cfg.node.n_os; D.Z = zeros(Kp, ns); D.m2 = zeros(Kp, ns);
    for s = 1:ns
        u = (randn(Kp, n-1) + 1i*randn(Kp, n-1)) / sqrt(2); w = u * Lr.';
        X = sort(Bref .* abs(w).^2, 2); D.Z(:,s) = X(:,cfg.q) ./ b0; D.m2(:,s) = abs(w*g).^2;
    end
else
    % eigenvalues of the window covariance C, and eigenvalue x squared test-cell component
    sB = sqrt(B(:, idx)); D.Lam = zeros(Kp, n); D.Z2 = zeros(Kp, n);
    for k = 1:Kp
        C = (sB(k,:).' * sB(k,:)) .* Rsp; C(ic,ic) = C(ic,ic) + target; C = (C + C.')/2;
        [V, E] = eig(C); e = max(diag(E), 0).';
        D.Lam(k,:) = e; D.Z2(k,:) = e .* V(ic,:).^2;
    end
end
end
