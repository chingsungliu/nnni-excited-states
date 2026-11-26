function [R, comp, sgn] = nnni_rcount(u, H, tau)
% NNNI_RCOUNT  Number of nodal domains of a grid vector (paper v106: the
% single counting rule for every R and R(phi_K) reported in Section 6).
%
%   R = nnni_rcount(u, H)        tau = 1e-8
%   R = nnni_rcount(u, H, tau)
%   [R, comp, sgn] = nnni_rcount(...)
%
% R is the number of connected components of the subgraph of the grid
% graph induced by the significant vertices
%       S = { p : |u_p| > tau * max_q |u_q| },
% keeping only the edges {p,q} with u_p*u_q > 0 (same sign).  The grid
% graph is the stencil of H: p ~ q iff H(p,q) ~= 0, p ~= q (three-, five-
% or seven-point Laplacian in 1D, 2D, 3D; the same edges as nnni_partition).
% Vertices outside S (exact zeros, rounding-level entries, far tails)
% belong to no domain; they are neither counted nor used to connect.
% Without the threshold (tau = 0) and with no zeros this is
% numel(nnni_partition(u,H)).
%
% comp(p) = domain label 1..R of vertex p (0 for p outside S);
% sgn(i)  = sign of domain i.
% A non-finite u gives R = NaN, comp = [], sgn = [].
if nargin < 3 || isempty(tau), tau = 1e-8; end
u = u(:);  n = numel(u);
if ~all(isfinite(u)), R = NaN; comp = []; sgn = []; return; end
sig = abs(u) > tau*max(abs(u));
[Ie, Je] = find(triu(H, 1));
keep = sig(Ie) & sig(Je) & (u(Ie).*u(Je) > 0);
c = conncomp(graph(Ie(keep), Je(keep), [], n));
[uc, ~, jc] = unique(c(sig));
R = numel(uc);
comp = zeros(n, 1);  comp(sig) = jc;
if nargout > 2
  sgn = zeros(R, 1);  us = u(sig);
  for i = 1:R, sgn(i) = sign(us(find(jc == i, 1))); end
end
end
