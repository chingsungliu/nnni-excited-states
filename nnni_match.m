function [ok, R, Rp] = nnni_match(u, phi, H, tau)
% NNNI_MATCH  Check of Definition def:Kth: the nodal domains of u and of
% phi (nnni_rcount, tau = 1e-8) correspond one-to-one, with the same signs,
% and each matched pair intersects.  Perfect matching on the bipartite graph
% of intersecting same-sign pairs, accepted for EITHER global sign of u
% (u and -u are both solutions; aligning by sign(u'phi) gives false
% negatives when the domains move, e.g. the 2D ring at Gamma >= 240).
% ok = false if R ~= R(phi) or u is not finite.
if nargin < 4 || isempty(tau), tau = 1e-8; end
ok = false;
[R, cu, su] = nnni_rcount(u, H, tau);  [Rp, cp, sp] = nnni_rcount(phi, H, tau);
if ~isfinite(R) || R ~= Rp, return; end
m = cu > 0 & cp > 0;
O = full(sparse(cu(m), cp(m), 1, R, Rp)) > 0;
for s = [1 -1]
  A = O & (s*su(:) == sp(:)');
  match = zeros(1, Rp);  cnt = 0;
  for i = 1:R
    [f, match] = augm(i, A, match, false(1, Rp));  cnt = cnt + f;
  end
  if cnt == R, ok = true; return; end
end
end

function [f, match] = augm(i, A, match, seen)
% augmenting path (Kuhn's algorithm)
f = false;
for j = find(A(i,:))
  if seen(j), continue; end
  seen(j) = true;
  if match(j) == 0, match(j) = i; f = true; return; end
  [g, m2] = augm(match(j), A, match, seen);
  if g, match = m2; match(j) = i; f = true; return; end
end
end
