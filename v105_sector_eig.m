function [mu, Phi, pos] = v105_sector_eig(H, Q, k)
% V105_SECTOR_EIG  Lowest k eigenpairs of H restricted to the sector span(Q).
%   Hs = Q'*H*Q;  [V,D] = eigs(Hs, k, 0) with the fixed start vector
%   ones/sqrt(ns) in sector coordinates (not orthogonal to any target: the
%   lowest sector vector is positive in these coordinates), tol 1e-14.
%   Phi = Q*V (full-grid vectors), mu ascending.
%   The LOWEST vector of each sector is the Perron vector of the M-matrix Hs.
%   It is polished by three inverse-iteration steps v <- Hs\|v| ; for an
%   M-matrix the Cholesky factors and both triangular solves have no
%   cancellation, so the polished vector is entrywise positive in floating
%   point and Phi(:,1) has exactly the sign pattern fixed by the symmetry
%   (no rounding islands).  pos = true if that positivity check holds.
Hs = Q'*H*Q;  Hs = (Hs + Hs')/2;  ns = size(Hs,1);
k = min(k, ns);
if ns <= 600
  [V,D] = eig(full(Hs));  mu = diag(D);  [mu,o] = sort(mu);  V = V(:,o(1:k));  mu = mu(1:k);
else
  opts.tol = 1e-14;  opts.p = min(ns, max(2*k+20, 30));  opts.maxit = 3000;
  opts.v0 = ones(ns,1)/sqrt(ns);
  [V,D] = eigs(Hs, k, 0, opts);
  [mu,o] = sort(diag(D));  V = V(:,o);
end
v = V(:,1);
for t = 1:3, v = Hs\abs(v); v = v/norm(v); end
pos = all(v > 0);
V(:,1) = v;  mu(1) = v'*(Hs*v);
Phi = Q*V;
end
