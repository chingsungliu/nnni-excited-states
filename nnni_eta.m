function e = nnni_eta(H,nl,u,lam,normH)
% Normalized backward error of (u,lam) on the full NAEP (eq. for eta):
%   eta = || H u + p(u) - lam u ||_2
%         / ( (sqrt(||H||_1 ||H||_inf)+|lam|+1) ||u||_2 ).
if nargin < 5, normH = sqrt(norm(H,1)*norm(H,inf)); end
r = H*u + nl.p(u) - lam*u;
e = norm(r) / ((normH + abs(lam) + 1)*norm(u));
end
