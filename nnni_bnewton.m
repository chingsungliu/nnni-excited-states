function [lam,u,ok,nfact,eta,nback,lam0] = nnni_bnewton(H,h,d,nl,u,maxit,damped,normH,tol)
% NNNI_BNEWTON  Plain or damped bordered Newton from a given vector, with
% the rules of tab:robust (matlab_v102/run_v105_robust_v106, local bnewton,
% paper v123/v124), on
%   F(u,lam) = [H u + p(u) - lam u; (h^-d - u'u)/2]:
%   start u <- u/(h^{d/2}||u||), lam = Rayleigh quotient u'(H u + p(u))/u'u;
%   step: [w q] = J\[-r, u], dlam = (c - u'w)/(u'q), du = w + dlam q;
%   damped: t = 1, halve t while ||F(z + t dz)|| > (1 - t/2)||F(z)||, t >= 2^-10;
%   stop (ok = true) when eta < tol (1e-14) and |t*dlam| <= sqrt(tol)(1+|lam|)
%   or eta < tol/100 (the rule of N-NNI), else after maxit (80) steps or
%   at a non-finite step.
% nfact = steps taken (factorizations), nback = halvings in total,
% lam0 = initial Rayleigh quotient.  MGPE supported via nnni_loop_res/jac.
if nargin < 8 || isempty(normH), normH = sqrt(norm(H,1)*norm(H,inf)); end
if nargin < 9 || isempty(tol), tol = 1e-14; end
u = u/sqrt(h^d*(u'*u));
lam = (u'*(nnni_loop_res(H,nl,u,0)))/(u'*u);  lam0 = lam;
ok = false; nfact = 0; nback = 0;
Fn = @(u,lam) norm([nnni_loop_res(H,nl,u,lam); 0.5*(h^(-d) - u'*u)]);
for k = 1:maxit
  r = nnni_loop_res(H,nl,u,lam);  c = 0.5*(h^(-d) - u'*u);
  J = nnni_loop_jac(H,nl,u,lam);
  W = J\[-r, u];  nfact = nfact + 1;
  w = W(:,1); q = W(:,2);
  dlam = (c - u'*w)/(u'*q);  du = w + dlam*q;
  if any(~isfinite(du)) || ~isfinite(dlam), break; end
  t = 1;
  if damped
    F0 = norm([r; c]);
    while t > 2^-10 && ~(Fn(u + t*du, lam + t*dlam) <= (1 - t/2)*F0)
      t = t/2;  nback = nback + 1;
    end
  end
  u = u + t*du;  lam = lam + t*dlam;
  et = nnni_loop_eta(H,nl,u,lam,normH);
  % same stopping rule as N-NNI (nnni_loop_solve): eta < tol and the lambda
  % correction of this step is small, |t*dlam| <= sqrt(tol)*(1+|lam|), or eta < tol/100
  if et < tol && (abs(t*dlam) <= sqrt(tol)*(1+abs(lam)) || et < tol/100), ok = true; break; end
end
eta = nnni_loop_eta(H,nl,u,lam,normH);
if all(isfinite(u)), u = u/sqrt(h^d*(u'*u)); end
end
