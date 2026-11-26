function J = nnni_loop_jac(H, nl, u, lam)
% NNNI_LOOP_JAC  Jacobian (in u) of nnni_loop_res:
%   J = H + D(p'(u)) - lam I;
% MGPE: J = H + D(3 G u.^2 + 2 al H u.^2 - lam) + 4 al D(u) H D(u)
% (equal to the tridiagonal jm of run_v124_1d in 1D).
n = numel(u);
if isfield(nl, 'mgpe') && nl.mgpe
  Du = spdiags(u, 0, n, n);
  J = H + spdiags(3*nl.G*u.^2 + 2*nl.al*(H*(u.^2)) - lam, 0, n, n) + 4*nl.al*(Du*H*Du);
else
  J = H + spdiags(nl.dp(u) - lam, 0, n, n);
end
end
