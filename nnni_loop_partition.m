function P = nnni_loop_partition(H, u, tau, tau_blk)
% NNNI_LOOP_PARTITION  Partition of the CURRENT iterate u (Algorithm
% alg:partition, step (1) of the outer loop of nnni_loop_solve).
%
%   P = nnni_loop_partition(H, u)                tau = 100*eps, tau_blk = 1e-8
%   P = nnni_loop_partition(H, u, tau, tau_blk)
%
%   1) Z = { p : |u_p| <= tau*max|u| }  (u = 0 there in the inner phase);
%   2) blocks = connected components of the stencil graph of H on the other
%      vertices after removing the sign-change edges (u_p*u_q < 0);
%   3) every block with max_{p in block} |u_p| <= tau_blk*max|u| is moved
%      into Z (rounding-noise islands), and the components are recomputed.
% This is exactly the partition of nnni_robin_setup (matlab_v124) applied
% to u instead of phi_K; blocks are numbered by their smallest vertex index.
%
% Output: P.lab (n x 1, 0 on Z), P.comps{i}, P.signs(i), P.R, P.Z, P.nZ,
%         P.nsmall (number of islands moved into Z).
if nargin < 3 || isempty(tau), tau = 100*eps; end
if nargin < 4 || isempty(tau_blk), tau_blk = 1e-8; end
u = u(:);  n = numel(u);  a = abs(u);  Mx = max(a);
keep = a > tau*Mx;
[Ie, Je] = find(triu(H, 1));
same = keep(Ie) & keep(Je) & (u(Ie).*u(Je) > 0);
lab = blocklabels(Ie(same), Je(same), keep, n);
R = max([lab; 0]);
bmax = accumarray(lab(keep), a(keep), [max(R,1) 1], @max);
small = find(bmax(1:R) <= tau_blk*Mx);
nsmall = numel(small);
if nsmall > 0
  keep(ismember(lab, small)) = false;
  same = keep(Ie) & keep(Je) & (u(Ie).*u(Je) > 0);
  lab = blocklabels(Ie(same), Je(same), keep, n);
  R = max([lab; 0]);
end
[ls, ord] = sort(lab);  first = find(ls > 0, 1);
ord = ord(first:end);  ls = ls(first:end);
cuts = [0; find(diff(ls)); numel(ls)];
comps = cell(R, 1);  signs = zeros(R, 1);
for i = 1:R
  idx = sort(ord(cuts(i)+1:cuts(i+1)));
  comps{i} = idx;  signs(i) = sign(u(idx(1)));
end
Z = find(~keep);
P = struct('lab', lab, 'comps', {comps}, 'signs', signs, 'R', R, 'Z', Z, ...
           'nZ', numel(Z), 'nsmall', nsmall);
end

function lab = blocklabels(I, J, keep, n)
% connected components of the graph (keep, edges I-J); 0 outside keep;
% labels 1..R in order of the smallest vertex index of each component
c = conncomp(graph(I, J, [], n));  c = c(:);
lab = zeros(n, 1);
if ~any(keep), return; end
ck = c(keep);  kidx = find(keep);
[~, firstpos] = unique(ck, 'first');
[~, o] = sort(kidx(firstpos));
uc = unique(ck);  map = zeros(max(c), 1);  map(uc(o)) = 1:numel(uc);
lab(keep) = map(ck);
end
