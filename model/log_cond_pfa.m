function lP = log_cond_pfa(D, eta)
%LOG_COND_PFA  log P(alarm | texture) for each sample of WINDOW_DATA at threshold multiplier eta.
%   CA: Lemma 1, Eq. (6). The single positive eigenvalue lambda_+ is the root of the secular equation of a
%       rank-one update, found by 50 bisections.
%   OS: Marcum Q function of the test cell given the reference cells, averaged over the speckle draws.
if strcmp(D.detector, 'OS')
    lQ = zeros(size(D.Z));
    for s = 1:size(D.Z, 2)
        lQ(:,s) = log_marcum_q1(sqrt(2*D.m2(:,s)/D.v), sqrt(2*eta*D.Z(:,s)/D.v));
    end
    m = max(lQ, [], 2); lP = m + log(mean(exp(lQ - m), 2));
else
    t = eta/D.M; rho = 1 + t; dd = -t*D.Lam; Z2 = D.Z2;
    lo = zeros(size(Z2,1), 1); hi = rho*sum(Z2, 2);         % bracket of lambda_+
    for it = 1:50
        mid = (lo + hi)/2; neg = 1 - rho*sum(Z2 ./ (mid - dd), 2) < 0;
        lo(neg) = mid(neg); hi(~neg) = mid(~neg);
    end
    lp = (lo + hi)/2; den = lp - dd;
    lP = (D.n - 1)*log(lp) - sum(log(den), 2) - log(rho*sum(Z2 ./ den.^2, 2));
end
end

function lq = log_marcum_q1(a, b)
% log Q1(a,b) by the Neumann series with scaled Bessel functions (stable for large b)
x = a.*b; sm = a < b; r = zeros(size(a));
r(sm) = a(sm)./b(sm); r(~sm) = b(~sm)./max(a(~sm), realmin);
S0 = zeros(size(a)); S1 = S0; tk = ones(size(a));
for k = 0:60
    term = tk .* besseli(k, x, 1);
    S0 = S0 + term; if k >= 1, S1 = S1 + term; end
    tk = tk .* r;
    if max(term(:) ./ max(S0(:), realmin)) < 1e-10, break; end
end
lq = zeros(size(a));
lq(sm)  = -(a(sm) - b(sm)).^2/2 + log(S0(sm));
lq(~sm) = log(max(1 - exp(-(a(~sm) - b(~sm)).^2/2) .* S1(~sm), realmin));
end
