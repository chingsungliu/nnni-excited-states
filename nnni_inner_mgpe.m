function [uhat,lamhat,etahat,nit,info,hist] = nnni_inner_mgpe(H,nl,S,v,h,d,tol,maxit)
% NNNI_INNER_MGPE  nnni_inner_robin for the MGPE (local function inner_mgpe
% of matlab_v124/run_v124_1d, generalized to any d): block residual
%   r_i = M_i v + G v.^3 + 2 al (H_i v.^2).*v - lam v,   H_i = H(Omega_i,Omega_i),
% with M_i the block matrix of S (here: the cut-coupling matrix of
% nnni_loop_cutW).  Same min-ratio, step, line search (rule 'half') and
% stopping test as nnni_inner_robin; same outputs.
R = S.R;  n = size(H,1);  hd = h^d;  Mi = S.M;
Hi = cell(R,1);  for i = 1:R, Hi{i} = H(S.comps{i},S.comps{i}); end
normH = sqrt(norm(H,1)*norm(H,inf));
th = zeros(maxit,1);  hl = nan(maxit+1,1);  hdel = nan(maxit+1,1);  stopw = 'maxit';
lam = mr(Mi,Hi,nl,v);  hl(1) = lam;  nit = 0;
for it = 1:maxit
  nit = it;
  sv = 0;  for i = 1:R, sv = sv + v{i}'*v{i}; end
  num = 0.5*(1/hd - sv);  den = 0;  di = cell(R,1);  qi = cell(R,1);
  for i = 1:R
    ri = resm(nl,Mi{i},Hi{i},v{i},lam);
    Wi = jm(nl,Mi{i},Hi{i},v{i},lam)\[-ri, v{i}];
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
      hi = resm(nl,Mi{i},Hi{i},trial{i},lam);
      ok = ok && all(hi >= 0.5*theta*delta*v{i});
    end
    if ok, break; else, theta = theta/2; end
  end
  th(it) = theta;  v = trial;  lam = mr(Mi,Hi,nl,v);  hl(it+1) = lam;
  rr = 0;  for i = 1:R, rr = rr + norm(resm(nl,Mi{i},Hi{i},v{i},lam)); end
  if rr/(normH + abs(lam) + 1) < tol, stopw = 'tol'; break; end
end
uhat = zeros(n,1);  mass = zeros(R,1);
for i = 1:R, uhat(S.comps{i}) = S.signs(i)*v{i};  mass(i) = hd*(v{i}'*v{i}); end
lamhat = lam;
etahat = nnni_loop_eta(H,nl,uhat,lamhat,normH);
info.theta = th(1:nit);  info.ndamped = sum(info.theta < 1);
ndel = nit + strcmp(stopw,'delta<=0');
hist.lam = hl(1:nit+1);  hist.delta = hdel(1:ndel);  hist.mass = mass;  hist.stop = stopw;
end

function r = resm(nl, M, A, v, lam), r = M*v + nl.G*v.^3 + 2*nl.al*(A*(v.^2)).*v - lam*v; end
function J = jm(nl, M, A, v, lam)
m = numel(v);  Dv = spdiags(v, 0, m, m);
J = M + spdiags(3*nl.G*v.^2 + 2*nl.al*(A*(v.^2)) - lam, 0, m, m) + 4*nl.al*(Dv*A*Dv);
end
function lam = mr(Mi,Hi,nl,v)
lam = inf;
for i = 1:numel(v), lam = min(lam, min((Mi{i}*v{i} + nl.G*v{i}.^3 + 2*nl.al*(Hi{i}*(v{i}.^2)).*v{i})./v{i})); end
end
