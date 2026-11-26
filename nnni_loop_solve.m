function o = nnni_loop_solve(H,h,d,nl,K,phi,lamt,par)
% NNNI_LOOP_SOLVE  N-NNI with the re-partition outer loop ("C2_1").
%
%   o = nnni_loop_solve(H,h,d,nl,K,phi,lamt,par)
%
% H = A + D(V) (sparse, symmetric, nonpositive off-diagonal), h, d, the
% nonlinearity nl (nl.p, nl.dp, nl.f0 = f(0); or the MGPE with nl.mgpe =
% true, nl.G, nl.al), K, the linear vector phi = phi_K and its computed
% eigenvalue lamt.
%
% Outer iteration k = 0,1,2,... from u^(0) = phi_K (canonical sign,
% h^d|phi|^2 = 1), lambda = lamt:
%   (1) partition from the current u (nnni_loop_partition):
%       Z = {|u_p| <= par.tau*max|u|}, par.tau = 100 eps; blocks = components
%       after removing the sign-change edges; blocks with max|u| <=
%       par.tau_blk*max|u| (1e-8) moved into Z.
%   (2) interface potential, CUT-COUPLING formula at every k, k = 0 included
%       (nnni_loop_cutW):  W_p = sum_{q~p, q in another block} |H_pq||u_q|/|u_p|.
%       At k = 0 (u = phi_K) this is the paper's eq:W up to the eigenvector
%       residual and the coupling to Z (relres, k = 0).  o.W0 = 'cut'.
%       Option par.W0 = 'robin': at k = 0 ONLY, the paper's eq:W
%       (diag M_i = lamt + in-block coupling, M_i|phi_i| = lamt|phi_i|
%       exactly), i.e. the first outer iteration of the one-shot v124
%       method; k >= 1 always use the cut formula.
%   (3) inner N-NNI (nnni_inner_robin; nnni_inner_mgpe for the MGPE) on
%       the blocks A_i + D(V_i + W_i) from |u| on the blocks, jointly
%       normalized; par.tol_inner (1e-12), par.maxit (200).
%   (4) ONE bordered Newton step on the full NAEP with renormalization
%       (nnni_loop_newton = the step of nnni_outer; skipped if |S| <= par.tolS).
%   (5) stop when eta(u,lambda) < par.tol (1e-14, the tol of the paper,
%       eta of eq:eta) AND lambda is settled: the lambda correction sigma of
%       this Newton step satisfies |sigma| <= par.tol_sig*(1+|lambda|)
%       (tol_sig = sqrt(tol) = 1e-7; the step is quadratic, so the lambda
%       error after it is O(sigma^2)) or eta < par.tol_deep (= tol/100).
%       Reason: eta is normalized by ||H|| ~ h^-2 and cannot see a lambda
%       error below about eta*||H||; at 1D N = 1048576 (||H|| = 8.6e9) the
%       loop met eta = 5.5e-15 < tol with lambda wrong by 1.5e-5.
%       Further stops: par.maxout (30) outer iterations, a non-finite
%       iterate, or a STALL: tol <= eta < par.tol_stall (1e-12) and eta not
%       reduced by a factor 10 from the previous outer iteration.
%   (6) polish, only if the loop did not reach tol but its last eta is
%       below par.tol_stall: up to par.npolish (3) further bordered Newton
%       steps on the full NAEP (stop at eta < tol; the iterate of smallest
%       eta is kept).  Otherwise the last outer iterate is returned.
% No continuation.
%
% Output (fields of nnni_solve_robin, matlab_v124, plus the loop):
%   K, R0, nZ, nsmall, gmin, gmax, relres  (partition and W at k = 0)
%   R = nnni_rcount(uref,H,1e-8), Rphi, match (def:Kth check vs phi_K,
%       nnni_match), conv (eta_ref < tol), why ('eta<tol','stall+polish',
%       'maxout', 'maxout+polish', 'nonfinite')
%   lamref, etaref, uref                     final iterate
%   lamhat, etahat, uhat                     first inner output (k = 0)
%   eta1                                     eta after the first Newton step
%   newton = steps = total bordered Newton steps (loop + polish), npolish
%   inner = total inner steps, ndamped (all inner phases), outer = number of
%       outer iterations, fact = inner + newton (factorization equivalents)
%   thr = lamt + f(0), gap0 = lambda^(0) - thr, lfirst, mono, minmass,
%       hist, theta: certificate and history of the FIRST inner phase
%       (as nnni_solve_robin)
%   dlam = |lamhat - lamref|, du = h^{d/2}|uhat - s uref|
%   Smin: smallest |S| of the Newton steps
%   outer history: o.ohist (one row per outer iteration), o.ocols (names):
%     k, R, nZ, nsmall, inner, ndamped, lam0 (= lambda^(0)), mu (= max_i
%     lambda_min(M_i) + f(0) if par.cert, else NaN), gap0 (= lam0 - mu),
%     lfirst (first l with lambda^(l) > mu), mono, minmass, etahat (inner
%     output, before Newton), lamhat, S, eta (after Newton), lam (after
%     Newton), nflip (vertices with |u| > 1e-8 max whose sign changed
%     with respect to the previous outer iterate), sigma (= lam - lamhat)
%   o.ihist{k+1}: inner history of outer iteration k (lam, delta, theta, mass, stop)
%   timings: t_setup (partition + W, all k), t_inner (all inner phases),
%     t_outer (all Newton steps incl. polish), t_cert (certificate eigs,
%     NOT included in the others), t_total (whole call minus t_cert).
%
% par fields (defaults): tol_inner 1e-12, maxit 200, tol 1e-14, tolS 1e-12,
%   maxout 30, tau 100*eps, tau_blk 1e-8, tol_stall 1e-12, npolish 3,
%   cert true (per-block lambda_min by eig/eigs, timed separately),
%   tol_sig sqrt(tol), tol_deep tol/100, W0 'cut' (or 'robin', k = 0 only).
t_all = tic;
par = setdef(par, 'tol_inner', 1e-12);  par = setdef(par, 'maxit', 200);
par = setdef(par, 'tol', 1e-14);        par = setdef(par, 'tolS', 1e-12);
par = setdef(par, 'maxout', 30);        par = setdef(par, 'tau', 100*eps);
par = setdef(par, 'tau_blk', 1e-8);     par = setdef(par, 'tol_stall', 1e-12);
par = setdef(par, 'npolish', 3);        par = setdef(par, 'cert', true);
par = setdef(par, 'tol_sig', sqrt(par.tol));  par = setdef(par, 'tol_deep', 0.01*par.tol);
par = setdef(par, 'W0', 'robin');
if ~isfield(nl,'f0'), nl.f0 = 0; end
ismg = isfield(nl,'mgpe') && nl.mgpe;
n = size(H,1);  hd = h^d;  normH = sqrt(norm(H,1)*norm(H,inf));
phi = phi(:);  [~,mm] = max(abs(phi));  phi = phi*sign(phi(mm));
phi = phi/(sqrt(hd)*norm(phi));
ocols = {'k','R','nZ','nsmall','inner','ndamped','lam0','mu','gap0','lfirst','mono','minmass', ...
         'etahat','lamhat','S','eta','lam','nflip','sigma'};
oh = zeros(0, numel(ocols));  ih = {};
u = phi;  lam = lamt;
t_part = 0;  t_inn = 0;  t_newt = 0;  t_cert = 0;
nin = 0;  ndamp = 0;  nnw = 0;  Smin = inf;  eta_prev = inf;  why = 'maxout';
sgprev = [];  conv = false;  eta = inf;  first = struct();
for k = 0:par.maxout-1
  % (1)-(2) partition and cut-coupling W from the current u
  t0 = tic;
  P = nnni_loop_partition(H, u, par.tau, par.tau_blk);
  if k == 0, S = nnni_loop_cutW(H, u, P, lamt, par.W0); else, S = nnni_loop_cutW(H, u, P); end
  v0 = cell(S.R,1);  ss = 0;
  for i = 1:S.R, v0{i} = abs(u(S.comps{i})); ss = ss + v0{i}'*v0{i}; end
  nf = sqrt(hd*ss);  for i = 1:S.R, v0{i} = v0{i}/nf; end
  t_part = t_part + toc(t0);
  % certificate threshold mu = max_i lambda_min(M_i) + f(0) (timed apart)
  mu = NaN;
  if par.cert
    t0 = tic;  mu = -inf;
    for i = 1:S.R, mu = max(mu, lmin(S.M{i})); end
    mu = mu + nl.f0;  t_cert = t_cert + toc(t0);
  end
  sg = sign(u);  sg(abs(u) <= 1e-8*max(abs(u))) = 0;
  if isempty(sgprev), nflip = 0; else, nflip = sum(sg.*sgprev < 0); end
  sgprev = sg;
  % (3) inner N-NNI on the blocks
  t0 = tic;
  if ismg
    [uhat,lamhat,etahat,ni,info,hi] = nnni_inner_mgpe(H,nl,S,v0,h,d,par.tol_inner,par.maxit);
  else
    [uhat,lamhat,etahat,ni,info,hi] = nnni_inner_robin(H,nl,S,v0,h,d,par.tol_inner,par.maxit);
  end
  t_inn = t_inn + toc(t0);
  nin = nin + ni;  ndamp = ndamp + info.ndamped;
  hi.theta = info.theta;  ih{end+1} = hi;  %#ok<AGROW>
  lf = find(hi.lam > mu, 1) - 1;  if isempty(lf), lf = NaN; end
  mono = all(diff(hi.lam) > 0);
  if k == 0
    first = struct('R0',S.R,'nZ',S.nZ,'nsmall',S.nsmall,'gmin',S.gmin,'gmax',S.gmax, ...
                   'relres',S.relres,'uhat',uhat,'lamhat',lamhat,'etahat',etahat,'hist',hi, ...
                   'theta',info.theta);
  end
  % (4) one bordered Newton step on the full NAEP
  t0 = tic;
  [u, lam, Sch] = nnni_loop_newton(H, nl, uhat, lamhat, h, d, par.tolS);
  t_newt = t_newt + toc(t0);
  nnw = nnw + 1;  Smin = min(Smin, abs(Sch));
  if all(isfinite(u)) && isfinite(lam), eta = nnni_loop_eta(H, nl, u, lam, normH); else, eta = NaN; end
  if k == 0, eta1 = eta; end
  oh(end+1,:) = [k, S.R, S.nZ, S.nsmall, ni, info.ndamped, hi.lam(1), mu, hi.lam(1)-mu, lf, mono, ...
                 min(hi.mass), etahat, lamhat, Sch, eta, lam, nflip, lam - lamhat];  %#ok<AGROW>
  % (5) stopping tests
  if ~isfinite(eta), why = 'nonfinite'; break; end
  sig = lam - lamhat;                 % lambda correction of this Newton step
  if eta < par.tol && (abs(sig) <= par.tol_sig*(1 + abs(lam)) || eta < par.tol_deep)
    conv = true; why = 'eta<tol'; break;
  end
  if eta >= par.tol && eta < par.tol_stall && eta > 0.1*eta_prev, why = 'stall'; break; end
  eta_prev = eta;
end
% (6) polish only near tol
npol = 0;
if ~conv && isfinite(eta) && eta < par.tol_stall
  bu = u;  bl = lam;  be = eta;
  t0 = tic;
  for t = 1:par.npolish
    [u, lam, Sch] = nnni_loop_newton(H, nl, u, lam, h, d, par.tolS);
    npol = npol + 1;  Smin = min(Smin, abs(Sch));
    if ~all(isfinite(u)), break; end
    e = nnni_loop_eta(H, nl, u, lam, normH);
    if e < be, bu = u; bl = lam; be = e; end
    if e < par.tol, break; end
  end
  t_newt = t_newt + toc(t0);
  u = bu;  lam = bl;  eta = be;  conv = eta < par.tol;  why = [why '+polish'];
end
nnw = nnw + npol;
uref = u;  lamref = lam;
t0 = tic;
if all(isfinite(uref))
  R = nnni_rcount(uref,H,1e-8);  okm = nnni_match(uref, phi, H);
else
  R = NaN;  okm = false;
end
t_cert = t_cert + toc(t0);   % counting is not part of the algorithm
thr = lamt + nl.f0;
h1 = first.hist;
lf1 = find(h1.lam > thr, 1) - 1;  if isempty(lf1), lf1 = NaN; end
s = sign(first.uhat'*uref);  if ~(s ~= 0), s = 1; end
o = struct('K',K,'R0',first.R0,'nZ',first.nZ,'nsmall',first.nsmall,'gmin',first.gmin,'gmax',first.gmax, ...
  'relres',first.relres,'R',R,'Rphi',nnni_rcount(phi,H,1e-8),'match',okm,'conv',conv,'why',why, ...
  'lamref',lamref,'lamhat',first.lamhat,'etahat',first.etahat,'eta1',eta1,'etaref',eta, ...
  'newton',nnw,'steps',nnw,'npolish',npol,'Smin',Smin,'inner',nin,'ndamped',ndamp, ...
  'outer',size(oh,1),'fact',nin+nnw,'lamt',lamt,'thr',thr,'gap0',h1.lam(1)-thr,'lfirst',lf1, ...
  'mono',all(diff(h1.lam) > 0),'minmass',min(h1.mass),'dlam',abs(first.lamhat-lamref), ...
  'du',sqrt(hd)*norm(first.uhat-s*uref),'W0',par.W0, ...
  't_setup',t_part,'t_inner',t_inn,'t_outer',t_newt,'t_cert',t_cert,'t_total',0, ...
  'uref',uref,'uhat',first.uhat,'hist',h1,'theta',first.theta);
o.ohist = oh;  o.ocols = ocols;  o.ihist = ih;
o.t_total = toc(t_all) - t_cert;
end

% ----------------------------------------------------------------------
function e = lmin(M)
% smallest eigenvalue of a symmetric positive definite block (M-matrix)
m = size(M,1);
if m <= 500
  e = min(eig(full(M)));
else
  op.tol = 1e-10;  op.maxit = 500;
  e = eigs(M, 1, 0, op);    % shift-invert at 0: smallest (positive) eigenvalue
end
end
function s = setdef(s, f, v)
if ~isfield(s, f) || isempty(s.(f)), s.(f) = v; end
end
