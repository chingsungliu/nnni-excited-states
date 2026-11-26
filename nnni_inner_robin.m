function [uhat,lamhat,etahat,nit,info,hist] = nnni_inner_robin(H,nl,S,v,h,d,tol,maxit)
% NNNI_INNER_ROBIN  Inner phase (Algorithm alg:NNNI) on the Robin blocks of
% nnni_robin_setup.  Identical to nnni_inner_hist (paper v102-v123): the
% same min-ratio rule, the same block-arrow Newton step, the same line
% search (rule 'half': h_i(theta) >= theta*delta*v_i/2), the same stopping
% test; the only change is the block matrix H(Omega_i,Omega_i) -> S.M{i}.
%
%   H   full matrix A + D(V)  (only for the norm in the stopping test and
%       for eta_hat on the FULL problem);  S from nnni_robin_setup;
%   v   cell of positive start vectors (|phi| on the blocks, jointly
%       normalized, h^d sum |v_i|^2 = 1).
% Output: uhat (zero on Z), lamhat, etahat = eta of (uhat,lamhat) on the
% full NAEP, nit, info.theta/ndamped, hist.lam (l = 0..nit), hist.delta,
% hist.mass (h^d|v_i|^2 of the output), hist.stop.
R = S.R;  n = size(H,1);  hd = h^d;  Mi = S.M;
normH = sqrt(norm(H,1)*norm(H,inf));
th = zeros(maxit,1);  hl = nan(maxit+1,1);  hdel = nan(maxit+1,1);  stopw = 'maxit';
lam = minratio(Mi,nl,v);  hl(1) = lam;  nit = 0;
for it = 1:maxit
  nit = it;
  sv = 0;  for i = 1:R, sv = sv + v{i}'*v{i}; end
  num = 0.5*(1/hd - sv);  den = 0;  di = cell(R,1);  qi = cell(R,1);
  for i = 1:R
    ri = Mi{i}*v{i} + nl.p(v{i}) - lam*v{i};
    m  = numel(v{i});
    Ji = Mi{i} + spdiags(nl.dp(v{i}) - lam, 0, m, m);
    Wi = Ji\[-ri, v{i}];
    di{i} = Wi(:,1);  qi{i} = Wi(:,2);
    num = num - v{i}'*di{i};  den = den + v{i}'*qi{i};
  end
  delta = num/den;  hdel(it) = delta;
  if ~(delta > 0), nit = it - 1; stopw = 'delta<=0'; break; end
  theta = 1;  trial = v;
  for ls = 1:60
    ss = 0;
    for i = 1:R, wi = v{i} + theta*(di{i} + delta*qi{i}); trial{i} = wi; ss = ss + wi'*wi; end
    nf = sqrt(hd)*sqrt(ss);  ok = true;
    for i = 1:R
      trial{i} = trial{i}/nf;
      hi = Mi{i}*trial{i} + nl.p(trial{i}) - lam*trial{i};
      ok = ok && all(hi >= 0.5*theta*delta*v{i});
    end
    if ok, break; else, theta = theta/2; end
  end
  th(it) = theta;  v = trial;
  lam = minratio(Mi,nl,v);  hl(it+1) = lam;
  rr = 0;  for i = 1:R, rr = rr + norm(Mi{i}*v{i} + nl.p(v{i}) - lam*v{i}); end
  if rr/(normH + abs(lam) + 1) < tol, stopw = 'tol'; break; end
end
uhat = zeros(n,1);  mass = zeros(R,1);
for i = 1:R, uhat(S.comps{i}) = S.signs(i)*v{i};  mass(i) = hd*(v{i}'*v{i}); end
lamhat = lam;
etahat = nnni_eta(H,nl,uhat,lamhat,normH);
info.theta = th(1:nit);  info.ndamped = sum(info.theta < 1);
ndel = nit + strcmp(stopw,'delta<=0');
hist.lam = hl(1:nit+1);  hist.delta = hdel(1:ndel);  hist.mass = mass;  hist.stop = stopw;
end

function lam = minratio(Mi,nl,v)
lam = inf;
for i = 1:numel(v), lam = min(lam, min((Mi{i}*v{i} + nl.p(v{i}))./v{i})); end
end
