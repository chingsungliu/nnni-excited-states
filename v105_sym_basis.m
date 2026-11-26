function Q = v105_sym_basis(N, pat, swap)
% V105_SYM_BASIS  Orthonormal basis of a symmetry sector of the tensor grid
% x_i = -L + i*h, i = 1..N (N even), used by nnni_build (vector index
% p = i1 + (i2-1)*N [+ (i3-1)*N^2], i1 = x index, as in ndgrid + X(:)).
%
%   pat  : char vector, one letter per dimension (x first):
%            'e' = even under that reflection  (x_k -> -x_k),
%            'o' = odd  under that reflection,
%            'n' = no restriction in that dimension.
%   swap : (2D only, pat = 'ee' or 'oo')  +1 = symmetric, -1 = antisymmetric
%          under the diagonal swap S: (x,y) -> (y,x);  0 (default) = none.
%
% The reflections are exact permutations of the grid (x_{N+1-i} = -x_i),
% so H*Q = Q*(Q'*H*Q) for H = A + D(V) whenever V has the symmetry.  The
% columns of Q are (e_p +/- e_{Pp})/sqrt(2) folds, so every sector matrix
% Q'*H*Q is again a symmetric M-matrix (nonpositive off-diagonal entries).
% Points fixed by an antisymmetry (the diagonal for swap = -1) get no
% column: the sector vectors vanish there exactly.
if nargin < 3, swap = 0; end
d = numel(pat);
if any(pat ~= 'n') && mod(N,2) ~= 0, error('v105_sym_basis: N must be even'); end
m = N/2;  k = (1:m)';  s2 = 1/sqrt(2);
E1 = sparse([m+k; m+1-k], [k; k], [s2*ones(m,1);  s2*ones(m,1)], N, m);
O1 = sparse([m+k; m+1-k], [k; k], [s2*ones(m,1); -s2*ones(m,1)], N, m);
B = cell(1,d);
for j = 1:d
  switch pat(j)
    case 'e', B{j} = E1;
    case 'o', B{j} = O1;
    case 'n', B{j} = speye(N);
    otherwise, error('v105_sym_basis: pattern letters are e, o, n');
  end
end
Q = B{1};
for j = 2:d, Q = kron(B{j}, Q); end
if swap ~= 0
  if d ~= 2 || pat(1) ~= pat(2) || pat(1) == 'n'
    error('v105_sym_basis: swap needs d = 2 and pat = ''ee'' or ''oo''');
  end
  % quadrant coordinates (k,l), index k + (l-1)*m, k = x index
  [KK,LL] = ndgrid(1:m, 1:m);
  idx = @(a,b) a + (b-1)*m;
  if swap > 0
    dg = find(KK(:) == LL(:));  od = find(KK(:) > LL(:));
    nd = numel(dg);  no = numel(od);
    rows = [idx(KK(dg),LL(dg)); idx(KK(od),LL(od)); idx(LL(od),KK(od))];
    cols = [(1:nd)'; nd+(1:no)'; nd+(1:no)'];
    vals = [ones(nd,1); s2*ones(no,1); s2*ones(no,1)];
    S = sparse(rows, cols, vals, m*m, nd+no);
  else
    od = find(KK(:) > LL(:));  no = numel(od);
    rows = [idx(KK(od),LL(od)); idx(LL(od),KK(od))];
    cols = [(1:no)'; (1:no)'];
    vals = [s2*ones(no,1); -s2*ones(no,1)];
    S = sparse(rows, cols, vals, m*m, no);
  end
  Q = Q*S;
end
end
