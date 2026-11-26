function r = nnni_loop_res(H, nl, u, lam)
% NNNI_LOOP_RES  Residual of the full NAEP  r = H u + p(u) - lam u.
% MGPE (nl.mgpe = true; untrapped, H = A):
%   r = H u + G u.^3 + 2 al (H u.^2).*u - lam u   (Example exp:1dcoverage).
if isfield(nl, 'mgpe') && nl.mgpe
  r = H*u + nl.G*u.^3 + 2*nl.al*(H*(u.^2)).*u - lam*u;
else
  r = H*u + nl.p(u) - lam*u;
end
end
