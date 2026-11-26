function S = nnni_loop_cutW(H, u, P, lamt, mode)
% NNNI_LOOP_CUTW  Block matrices with the cut-coupling interface potential
% of the CURRENT iterate u (step (2) of the outer loop of nnni_loop_solve).
%
%   S = nnni_loop_cutW(H, u, P)          P from nnni_loop_partition(H,u)
%   S = nnni_loop_cutW(H, u, P, lamt)    also the rounding check relres
%   S = nnni_loop_cutW(H, u, P, lamt, 'robin')   the paper's eq:W instead
%       (used by nnni_loop_solve only at k = 0 with par.W0 = 'robin'):
%       diag M_i = lamt + sum_{q~p, q in Omega_i} |H_pq||u_q|/|u_p|, i.e.
%       W_p = lamt + c_p - H_pp, so M_i|u_i| = lamt|u_i| exactly (W may be < 0).
%
% For p in block Omega_i:
%   W_p = sum_{q ~ p, q in another block Omega_j (j ~= i)} |H_pq| |u_q| / |u_p|  (>= 0),
%   M_i = H(Omega_i,Omega_i) + D(W_i)  =  A_i + D(V_i + W_i).
% Neighbours in Z do not contribute.  M_i is a symmetric irreducible
% nonsingular M-matrix (W >= 0).
% For u = phi_K an exact eigenvector with no neighbour in Z, W equals the
% paper's eq:W (M_i|phi_i| = lamt|phi_i|); in floating point the two differ
% by the eigenvector residual and the coupling to Z (reported as relres).
% For a solution u* of the NAEP, (|u*_i|, lambda*) solves the block
% equations exactly (generalized Perron identity), so u* is a fixed point.
%
% Output S (format of nnni_inner_robin): comps, signs, M, R, Z, nZ, nsmall,
%   W (n x 1, 0 on Z), gmin/gmax = min/max of W over the blocks,
%   ncut = number of cut edges, relres (only with lamt):
%   max_i ||M_i|u_i| - lamt|u_i|||_inf / (max(max|diag M|,1) max|u|).
u = u(:);  n = numel(u);  a = abs(u);  lab = P.lab;
[I, J, Hv] = find(triu(H, 1));
c = lab(I) > 0 & lab(J) > 0 & lab(I) ~= lab(J);
w = abs(Hv(c));
s = accumarray(I(c), w.*a(J(c)), [n 1]) + accumarray(J(c), w.*a(I(c)), [n 1]);
W = zeros(n, 1);  in = lab > 0;  W(in) = s(in)./a(in);
if nargin >= 5 && strcmp(mode, 'robin')
  sb = lab(I) > 0 & lab(I) == lab(J);  wb = abs(Hv(sb));
  cb = accumarray(I(sb), wb.*a(J(sb)), [n 1]) + accumarray(J(sb), wb.*a(I(sb)), [n 1]);
  dH = full(diag(H));  W(in) = lamt + cb(in)./a(in) - dH(in);
end
R = P.R;  M = cell(R, 1);
relres = 0;  dmax = 0;  gmin = inf;  gmax = -inf;
for i = 1:R
  idx = P.comps{i};  m = numel(idx);
  M{i} = H(idx, idx) + spdiags(W(idx), 0, m, m);
  gmin = min(gmin, min(W(idx)));  gmax = max(gmax, max(W(idx)));
  if nargin >= 4
    relres = max(relres, norm(M{i}*a(idx) - lamt*a(idx), inf));
    dmax = max(dmax, max(abs(full(diag(M{i})))));
  end
end
if nargin >= 4, relres = relres/(max(dmax, 1)*max(a)); else, relres = NaN; end
S = struct('comps', {P.comps}, 'signs', P.signs, 'M', {M}, 'R', R, 'Z', P.Z, 'nZ', P.nZ, ...
           'nsmall', P.nsmall, 'W', W, 'gmin', gmin, 'gmax', gmax, 'ncut', sum(c), 'relres', relres);
end
