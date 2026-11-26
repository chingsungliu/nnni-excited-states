function [un, lamn, S, skipped] = nnni_loop_newton(H, nl, u, lam, h, d, tolS)
% NNNI_LOOP_NEWTON  ONE bordered Newton step on the full NAEP with
% renormalization (step (4) of nnni_loop_solve; the step of nnni_outer,
% eqs newton_global, newton_sigma, uref):
%   J = J(u,lam) (one factorization, two right-hand sides),
%   a = J\u,  b = J\r,  S = -u'a  (Schur indicator),
%   sigma = ((h^-d - u'u)/2 + u'b) / (u'a),
%   u <- (u + sigma a - b) / (h^{d/2}||.||),  lam <- lam + sigma.
% If |S| <= tolS the step is skipped (u, lam returned unchanged, skipped = true),
% as in nnni_outer.
if nargin < 7 || isempty(tolS), tolS = 1e-12; end
hd = h^d;
J = nnni_loop_jac(H, nl, u, lam);
r = nnni_loop_res(H, nl, u, lam);
X = J\[u, r];  a = X(:,1);  b = X(:,2);
S = -(u'*a);
if abs(S) <= tolS
  un = u;  lamn = lam;  skipped = true;  return;
end
sig = (0.5*(1/hd - u'*u) + u'*b) / (u'*a);
un = u + sig*a - b;  un = un/(sqrt(hd)*norm(un));  lamn = lam + sig;  skipped = false;
end
