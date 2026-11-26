function res = run_loop_revision(opt)
% RUN_LOOP_REVISION  Additional experiments for the revision (referee report
% on the N-NNI loop paper).  Solver, parameters, start data and the rules of
% Newton's method are those of run_loop_moving / run_loop_2d; nothing here
% changes any other driver.  No continuation.
%
%   A  Asymmetric potentials (nodes not fixed by any symmetry):
%        1D: V(x) = x^2/2 + b(x), b(x) = 2 exp(-2 (x-1)^2)            (off-centre
%            Gaussian bump), [-8,8], N = N1 (262144), K = 2, 3,
%            Gamma in {1,10,50,100,200,400,800};
%        2D: V = (x^2 + y^2)/2 + 2 exp(-2((x-1)^2 + (y-1/2)^2)) (the isotropic
%            trap of tab:strong with the same bump, off-centre in x and y),
%            [-8,8]^2, N = N2 (128), K = 3, Gamma in {0.1,1,10,50,100,200,400,800}.
%        2D stress case (opt.aniso, default true; rows with N = N2 after the
%            isotropic block): the anisotropic trap (x^2 + (1.3 y)^2)/2 of
%            tab:robust with the same bump, K = 3, same Gamma.
%        phi_K, lamt: eigs of H at shift 0 with the seeded start of run_loop_moving
%        part 1 (no symmetry sectors; all eigenvalues used are simple, gaps printed).
%        Per case: N-NNI (nnni_loop_solve, par of run_loop_moving), Newton's method
%        and damped Newton's method from phi_K (nnni_bnewton, lambda = Rayleigh
%        quotient, eta < 1e-14 or 80 steps), with the "yes / other / no" rule of
%        run_loop_moving; for every final state: lambda, R, ground state or not.
%   B  Ablation: ONE inner solve from phi_K (the first outer iteration of N-NNI,
%        u_hat and lambda_hat), then Newton's method (bordered, undamped, no
%        re-partition) from (u_hat, lambda_hat) to eta < 1e-14 or 80 steps; same
%        "yes / other / no" rule.  For the run_loop_moving cases (tab:strong) and
%        the cases of A.  Time = partition + W + inner phase of k = 0 + Newton.
%   C  Times of N-NNI, Newton's method and damped Newton's method for the
%        tab:strong cases (run_loop_moving: 1D trap K = 2, 3, N = N1; 2D ring
%        K = 3, N = N2).  The N-NNI rows must reproduce nnni_loop_moving.txt.
% Per-outer-iteration histories (eta_hat, eta after Newton, lambda, R, |Z|,
% sign flips) are the "ohist" lines printed for every case; the phase times of
% N-NNI (partition + W, inner, Newton) are on the "stop" line of every case.
% In every case: flip = fraction of the significant vertices (|u| > 1e-8 max)
% of u_ref whose sign differs from phi_K (global sign aligned by sign(u'phi)).
%
% Usage (MATLAB R2022a; log and .mat in the current folder):
%   run_loop_revision                          % parts A, B, C
%   run_loop_revision(struct('parts','AB'))
%   run_loop_revision(struct('N1',65536))      % smaller 1D grid (checking)
% Options: parts ('ABC'), N1 (262144), N2 (128), K1 ([2 3]), G1, G2,
%   maxit_newton (80), cert (true), W0 ('robin'), aniso (true), gs (true: ground state per
%   Gamma by N-NNI with K = 0), threads1 (true),
%   log ('nnni_loop_revision.txt'), mat ('nnni_loop_revision.mat').
if nargin < 1, opt = struct(); end
here = fileparts(mfilename('fullpath'));  addpath(here);
isoct = exist('OCTAVE_VERSION','builtin') > 0;
if isoct, addpath(fullfile(here,'octave_shim')); end
parts = getopt(opt,'parts','ABC');
logf = getopt(opt,'log','nnni_loop_revision.txt');  matf = getopt(opt,'mat','nnni_loop_revision.mat');
if ~isempty(logf), if exist(logf,'file'), delete(logf); end, diary(logf); diary on; end
fprintf('run_loop_revision start: %s\n', datestr(now));
if isoct, fprintf('platform: Octave %s (numbers for checking only)\n', version);
else
  fprintf('platform: MATLAB %s\n', version);
  if getopt(opt,'threads1',true), maxNumCompThreads(1); end
  fprintf('maxNumCompThreads = %d\n', maxNumCompThreads);
end
par = struct('tol_inner',1e-12,'maxit',200,'tol',1e-14,'tolS',1e-12,'maxout',30,'tau',100*eps, ...
             'tau_blk',1e-8,'tol_stall',1e-12,'npolish',3,'W0',getopt(opt,'W0','robin'),'cert',getopt(opt,'cert',true));
cfg.par = par;  cfg.maxitN = getopt(opt,'maxit_newton',80);  cfg.gs = getopt(opt,'gs',true);
N1 = getopt(opt,'N1',262144);  N2 = getopt(opt,'N2',128);
K1 = getopt(opt,'K1',[2 3]);
G1 = getopt(opt,'G1',[1 10 50 100 200 400 800]);  G2 = getopt(opt,'G2',[0.1 1 10 50 100 200 400 800]);
fprintf('nnni_loop_solve: tol = %g (eq:eta), maxout = %d, inner tol = %g, maxit = %d, W at k = 0: %s\n', ...
        par.tol, par.maxout, par.tol_inner, par.maxit, par.W0);
fprintf('Newton''s method / damped Newton''s method: from phi_K, lambda = Rayleigh quotient, stop eta < 1e-14 or %d steps\n', cfg.maxitN);
fprintf('ablation (part B): first inner solve of N-NNI, then Newton''s method from (u_hat, lambda_hat), no re-partition\n');
fprintf('sizes: N1 = %d (1D), N2 = %d (2D)\n', N1, N2);
if isoct, wid = {'Octave:singular-matrix','Octave:nearly-singular-matrix'};
else, wid = {'MATLAB:singularMatrix','MATLAB:nearlySingularMatrix'}; end
wst = cell(size(wid));
for w = 1:numel(wid), wst{w} = warning('query', wid{w}); warning('off', wid{w}); end
res = struct();  res.cols = colnames();  res.opt = opt;
runA = any(parts == 'A') || any(parts == 'B');
runC = any(parts == 'C') || any(parts == 'B');
cfg.ablate = any(parts == 'B');

% ====================== A (and B): asymmetric potentials ======================
if runA
  cfg.damped = any(parts == 'A');
  res.A = [];
  for K = K1
    P = setup_problem('asym1d', N1, K);
    banner(P, K);
    res.A = [res.A; runset(P, K, G1, cfg)];
  end
  P = setup_problem('asym2d', N2, 3);
  banner(P, 3);
  res.A = [res.A; runset(P, 3, G2, cfg)];
  if getopt(opt,'aniso',true)       % stress case: the anisotropic trap of tab:robust with the same bump
    P = setup_problem('asym2d_aniso', N2, 3);
    banner(P, 3);
    res.A = [res.A; runset(P, 3, G2, cfg)];
  end
end

% ====================== C (and B): tab:strong cases ======================
if runC
  cfg.damped = any(parts == 'C');
  res.C = [];
  for K = K1
    P = setup_problem('strong1d', N1, K);
    banner(P, K);
    res.C = [res.C; runset(P, K, G1, cfg)];
  end
  P = setup_problem('ring2d', N2, 3);
  banner(P, 3);
  res.C = [res.C; runset(P, 3, G2, cfg)];
end

% ====================== summaries ======================
if runA && any(parts == 'A')
  fprintf('\n######## summary A: asymmetric potentials (N-NNI vs Newton''s method vs damped Newton''s method) ########\n');
  sumtab(res.A, true);
end
if runC && any(parts == 'C')
  fprintf('\n######## summary C: tab:strong cases, times of all methods ########\n');
  sumtab(res.C, true);
end
if any(parts == 'B')
  fprintf('\n######## summary B: ablation (first inner solve of N-NNI, then Newton''s method without re-partition) ########\n');
  if isfield(res,'A'), fprintf('-- asymmetric cases (part A) --\n'); sumabl(res.A); end
  if isfield(res,'C'), fprintf('-- tab:strong cases (run_loop_moving) --\n'); sumabl(res.C); end
end

for w = 1:numel(wid), warning(wst{w}.state, wid{w}); end
fprintf(['\nColumns (case lines): R = nnni_rcount(u_ref,H,1e-8); out = outer iterations; inn = inner steps (all\n' ...
         'outer iterations); Nwt = bordered Newton steps of N-NNI; time = N-NNI from phi_K (eigs and certificate\n' ...
         'excluded); mt = def:Kth match with phi_K; cv = eta_ref < 1e-14; flip = fraction of the significant\n' ...
         'vertices (|u| > 1e-8 max) of u_ref whose sign differs from phi_K (global sign aligned).\n' ...
         'Newton / damped / ablation lines: lambda, R, eta, st = steps (factorizations of J), conv = yes (eta < 1e-14,\n' ...
         'def:Kth match with phi_K and |lambda - lambda_ref| < max(1e-8, 1e-12 ||H||), as run_loop_moving),\n' ...
         'oth (converged to another state; gs = 1 if it is the ground state: R = 1 and |lambda - lambda_gs| within\n' ...
         'the same tolerance), no (not converged in 80 steps); bt = backtracking halvings; time in s.\n' ...
         'ohist: k R nZ inn | lam0 mu gap0 lf | eta_hat -> eta (after Newton) | lam | nflip | sigma = lam - lamhat.\n']);
fprintf('\nrun_loop_revision end: %s\n', datestr(now));
if ~isempty(matf), save(matf, 'res'); end
if ~isempty(logf), diary off; end
end

% ======================================================================
function P = setup_problem(name, N, K)
% H, phi_K, lamt, phi_0, lam_0 for the four problem families.
L = 8;  t0 = tic;
switch name
  case 'strong1d'           % run_loop_moving part 1 (exactly)
    [H,h] = nnni_build(1,N,L,1);  d = 1;
    [Phi,dg] = eigs_seeded(H, K);
    desc = sprintf('tab:strong 1D trap V = x^2/2, N = %d', N);
  case 'asym1d'
    [H,h] = nnni_build(1,N,L,1);  d = 1;  x = -L + (1:N)'*h;
    H = H + spdiags(2*exp(-2*(x-1).^2), 0, N, N);
    [Phi,dg] = eigs_seeded(H, K);
    desc = sprintf('A: 1D asymmetric trap V = x^2/2 + 2exp(-2(x-1)^2), N = %d', N);
  case {'asym2d','asym2d_aniso'}
    if strcmp(name,'asym2d'), gam = [1 1]; else, gam = [1 1.3]; end
    [H,h] = nnni_build(2,N,L,gam);  d = 2;  x = -L + (1:N)'*h;  [X,Y] = ndgrid(x,x);
    H = H + spdiags(2*exp(-2*((X(:)-1).^2 + (Y(:)-0.5).^2)), 0, N^2, N^2);
    [Phi,dg] = eigs_seeded(H, K);
    desc = sprintf('A: 2D asymmetric trap V = (x^2+(%gy)^2)/2 + 2exp(-2((x-1)^2+(y-1/2)^2)), N = %d', gam(2), N);
  case 'ring2d'             % run_loop_moving part 2 (exactly)
    [H,h] = nnni_build(2,N,L,[]);  d = 2;
    Q = v105_sym_basis(N, 'ee', 1);
    [mu, Pp] = v105_sector_eig(H, Q, 3);
    Phi = Pp(:,1:2);  dg = mu(1:2);     % ground state and phi_3 (sector ee+); K = 3 by run_loop_moving
    desc = sprintf('tab:strong 2D isotropic trap, ring state (sector ee+, 2nd vector), N = %d', N);
  otherwise
    error('unknown problem %s', name);
end
P = struct('name',name,'H',H,'h',h,'d',d,'phi',Phi(:,end),'lamt',dg(end),'phi0',Phi(:,1),'lam0',dg(1), ...
           't_eig',toc(t0),'desc',desc,'dg',dg(:)');
P.normH = sqrt(norm(H,1)*norm(H,inf));
P.Rphi = nnni_rcount(P.phi, H, 1e-8);
P.x = -L + (1:N)'*h;
end
function [Phi,dg] = eigs_seeded(H, K)
% eigs at shift 0 with the seeded start of run_loop_moving part 1 / run_loop_1d
n = size(H,1);
if exist('OCTAVE_VERSION','builtin') == 0
  rs = RandStream('mt19937ar','Seed',1);  op.v0 = randn(rs,n,1);
else
  randn('seed',1);  op.v0 = randn(n,1);              %#ok<RAND> Octave stand-in
end
op.v0 = op.v0/norm(op.v0);  op.p = min(n, 2*(K+1)+40);  op.tol = 1e-13;
[Phi,Dg] = eigs(H, K+1, 0, op);
[dg,ord] = sort(diag(Dg),'ascend');  Phi = Phi(:,ord);
end
function banner(P, K)
fprintf('\n######## %s, K = %d (lamt = %.10f, R(phi) = %d, linear eigenvalues %s, setup %.2f s) ########\n', ...
        P.desc, K, P.lamt, P.Rphi, mat2str(P.dg, 8), P.t_eig);
if numel(P.dg) > 1
  fprintf('gap to the previous listed eigenvalue: %.4f\n', P.dg(end) - P.dg(end-1));
end
end

% ======================================================================
function T = runset(P, K, Gs, cfg)
T = [];
fprintf('%6s | %4s %4s %13s %9s %3s %4s %3s %7s %2s %2s %6s | %13s\n', 'Gamma','R','Rphi','lambda_ref','eta_ref', ...
        'out','inn','Nwt','time','mt','cv','flip','lambda_gs');
for G = Gs
  r = onecase(P, K, G, cfg);
  T = [T; find(strcmp(P.name, pnames())) P.d size(P.H,1) K r];  %#ok<AGROW>
end
end

function r = onecase(P, K, G, cfg)
H = P.H;  h = P.h;  d = P.d;  phi = P.phi;  nl = gpe(G);  normH = P.normH;
tsame = max(1e-8, 1e-12*normH);
% ground state (N-NNI with K = 0 from phi_0) for the "other" classification
lamgs = NaN;
if cfg.gs
  pg = cfg.par;  pg.cert = false;
  og = nnni_loop_solve(H, h, d, nl, 0, P.phi0, P.lam0, pg);
  if og.conv && og.R == 1, lamgs = og.lamref; end
end
% N-NNI
o = nnni_loop_solve(H, h, d, nl, K, phi, P.lamt, cfg.par);
tl = o.t_total;  flip = flipfrac(o.uref, phi, h, d);
fprintf('%6g | %4s %4d %13.8f %9.2e %3d %4d %3d %7.2f %2d %2d %6.4f | %13.8f\n', ...
  G, ns(o.R), o.Rphi, o.lamref, o.etaref, o.outer, o.inner, o.newton, tl, o.match, o.conv, flip, lamgs);
% Newton's method from phi_K
tp = tic;  [lp,up,okp,fp,ep,~,lam0] = nnni_bnewton(H,h,d,nl,phi,cfg.maxitN,false,normH,1e-14);  tp = toc(tp);
[Rp,mp,sp,gp] = classify(okp, up, lp, phi, H, o, tsame, lamgs);
fprintf('       Newton''s method:  lam0 %.6f -> lambda %15.8f R %4s eta %8.1e steps %2d       conv %3s gs %d mt %d time %7.2f\n', ...
        lam0, lp, ns(Rp), ep, fp, cvs(okp,sp), gp, mp, tp);
% damped Newton's method
if cfg.damped
  td = tic;  [ld,ud,okd,fd,ed,bd] = nnni_bnewton(H,h,d,nl,phi,cfg.maxitN,true,normH,1e-14);  td = toc(td);
  [Rd,md,sd,gd] = classify(okd, ud, ld, phi, H, o, tsame, lamgs);
  fprintf('       damped Newton:                      lambda %15.8f R %4s eta %8.1e steps %2d bt %3d conv %3s gs %d mt %d time %7.2f\n', ...
          ld, ns(Rd), ed, fd, bd, cvs(okd,sd), gd, md, td);
else
  ld = NaN; Rd = NaN; ed = NaN; fd = NaN; bd = NaN; okd = NaN; sd = NaN; md = NaN; gd = NaN; td = NaN;
end
% ablation: first inner solve, then Newton's method without re-partition
if cfg.ablate
  pa = cfg.par;  pa.maxout = 1;  pa.npolish = 0;  pa.cert = false;
  oa = nnni_loop_solve(H, h, d, nl, K, phi, P.lamt, pa);
  ta1 = oa.t_setup + oa.t_inner;
  ta = tic;  [la,ua,oka,fa,ea] = bnewton_from(H,h,d,nl,oa.uhat,oa.lamhat,cfg.maxitN,normH,1e-14);  ta = toc(ta) + ta1;
  [Ra,ma,sa,ga] = classify(oka, ua, la, phi, H, o, tsame, lamgs);
  fa_flip = NaN;  if all(isfinite(ua)), fa_flip = flipfrac(ua, phi, h, d); end
  fprintf('       ablation:  inner %3d, lamhat %.6f -> lambda %15.8f R %4s eta %8.1e steps %2d       conv %3s gs %d mt %d time %7.2f (inner %.2f)  flip %.4f\n', ...
          oa.inner, oa.lamhat, la, ns(Ra), ea, fa, cvs(oka,sa), ga, ma, ta, ta1, fa_flip);
else
  la = NaN; Ra = NaN; ea = NaN; fa = NaN; oka = NaN; sa = NaN; ma = NaN; ga = NaN; ta = NaN; ta1 = NaN; fa_flip = NaN;
  oa = struct('inner',NaN,'lamhat',NaN);
end
oh = o.ohist;  c = @(nm) find(strcmp(o.ocols, nm));
for j = 1:size(oh,1)
  fprintf('      ohist %2d %4d %6d %3d | %+.6e %+.6e %+9.1e %3s | %8.1e -> %8.1e | %.12f | %d | %+.1e\n', ...
    oh(j,c('k')), oh(j,c('R')), oh(j,c('nZ')), oh(j,c('inner')), oh(j,c('lam0')), oh(j,c('mu')), ...
    oh(j,c('gap0')), ns(oh(j,c('lfirst'))), oh(j,c('etahat')), oh(j,c('eta')), oh(j,c('lam')), oh(j,c('nflip')), oh(j,c('sigma')));
end
fprintf('      stop: %s (t_setup %.2f, t_inner %.2f, t_newton %.2f, t_cert %.2f)\n', o.why, o.t_setup, o.t_inner, o.t_outer, o.t_cert);
r = [G o.R o.Rphi o.lamref o.etaref o.outer o.inner o.newton o.npolish o.fact tl o.match o.conv flip ...
     o.t_setup o.t_inner o.t_outer lamgs ...
     lam0 lp Rp ep fp okp sp mp gp tp ...
     ld Rd ed fd bd okd sd md gd td ...
     oa.inner oa.lamhat la Ra ea fa oka sa ma ga ta ta1 fa_flip];
end
function c = pnames()
c = {'asym1d','asym2d','asym2d_aniso','strong1d','ring2d'};
end
function c = colnames()
c = {'case','dim','N','K','Gamma','R','Rphi','lamref','etaref','outer','inner','newton','npolish','fact','time','match','conv','flip', ...
     't_setup','t_inner','t_newton','lam_gs', ...
     'lam0','lam_plain','R_plain','eta_plain','steps_plain','conv_plain','same_plain','match_plain','gs_plain','t_plain', ...
     'lam_damped','R_damped','eta_damped','steps_damped','backtracks','conv_damped','same_damped','match_damped','gs_damped','t_damped', ...
     'inner_abl','lamhat_abl','lam_abl','R_abl','eta_abl','steps_abl','conv_abl','same_abl','match_abl','gs_abl','t_abl','t_abl_inner','flip_abl'};
end
function [R, m, same, gs] = classify(ok, u, lam, phi, H, o, tsame, lamgs)
R = rc(u, H);  m = all(isfinite(u)) && nnni_match(u, phi, H);
same = ok && m && o.conv && abs(lam - o.lamref) < tsame;
gs = ok && isfinite(lamgs) && R == 1 && abs(lam - lamgs) < tsame;
end

% ======================================================================
function sumtab(T, withdamped)
c = @(nm) find(strcmp(colnames(), nm));  pn = pnames();
fprintf('%-12s %7s %2s %5s | %3s %13s %8s %3s %4s %3s %6s %6s %2s | %5s %3s %6s %13s %3s %2s | %5s %3s %6s %13s %3s %2s\n', ...
  'case','N','K','Gamma','R','lambda_ref','eta_ref','Out','Inn','Nwt','Time','flip','mt', ...
  'Newt','st','time','lambda','R','gs','Damp','st','time','lambda','R','gs');
for j = 1:size(T,1)
  t = T(j,:);
  fprintf('%-12s %7d %2d %5g | %3s %13.8f %8.1e %3d %4d %3d %6.2f %6.4f %2d | %5s %3d %6.2f %13.7g %3s %2s', ...
    pn{t(1)}, t(3), t(4), t(c('Gamma')), ns(t(c('R'))), t(c('lamref')), t(c('etaref')), t(c('outer')), ...
    t(c('inner')), t(c('newton')), t(c('time')), t(c('flip')), t(c('match')), ...
    cvs(t(c('conv_plain')), t(c('same_plain'))), t(c('steps_plain')), t(c('t_plain')), t(c('lam_plain')), ...
    ns(t(c('R_plain'))), ns(t(c('gs_plain'))));
  if withdamped && ~isnan(t(c('conv_damped')))
    fprintf(' | %5s %3d %6.2f %13.7g %3s %2s', cvs(t(c('conv_damped')), t(c('same_damped'))), t(c('steps_damped')), ...
      t(c('t_damped')), t(c('lam_damped')), ns(t(c('R_damped'))), ns(t(c('gs_damped'))));
  end
  fprintf('\n');
end
for p = unique(T(:,1))'
  m = T(:,1) == p;
  fprintf('%s: N-NNI %d of %d converged to a state matching phi_K (def:Kth); Newton''s method: %s\n', pn{p}, ...
          sum(T(m,c('conv')) & T(m,c('match'))), sum(m), tally(T(m,:), 'plain'));
end
nok = sum(T(:,c('conv')) & T(:,c('match')));
fprintf('N-NNI: %d of %d cases converged to a state matching phi_K (def:Kth).\n', nok, size(T,1));
fprintf('Newton''s method: %s\n', tally(T, 'plain'));
if withdamped && ~all(isnan(T(:,c('conv_damped')))), fprintf('damped Newton''s method: %s\n', tally(T, 'damped')); end
end
function sumabl(T)
c = @(nm) find(strcmp(colnames(), nm));  pn = pnames();
fprintf('%-12s %7s %2s %5s | %3s %13s %3s %4s %6s | %5s %3s %6s | %4s %5s %3s %6s %13s %3s %2s %6s\n', 'case','N','K','Gamma', ...
  'R','lambda_ref','Out','Inn','Time','Newt','st','time','inn1','Abl','st','time','lambda','R','gs','flip');
for j = 1:size(T,1)
  t = T(j,:);
  fprintf('%-12s %7d %2d %5g | %3s %13.8f %3d %4d %6.2f | %5s %3d %6.2f | %4d %5s %3d %6.2f %13.7g %3s %2s %6.4f\n', ...
    pn{t(1)}, t(3), t(4), t(c('Gamma')), ns(t(c('R'))), t(c('lamref')), t(c('outer')), t(c('inner')), t(c('time')), ...
    cvs(t(c('conv_plain')), t(c('same_plain'))), t(c('steps_plain')), t(c('t_plain')), ...
    t(c('inner_abl')), cvs(t(c('conv_abl')), t(c('same_abl'))), t(c('steps_abl')), t(c('t_abl')), t(c('lam_abl')), ...
    ns(t(c('R_abl'))), ns(t(c('gs_abl'))), t(c('flip_abl')));
end
fprintf('ablation: %s\n', tally(T, 'abl'));
fprintf('(inn1 = inner steps of the first inner solve; Abl st = Newton steps after it; time = first partition + inner + Newton)\n');
end
function s = tally(T, nm)
c = @(f) find(strcmp(colnames(), f));
cv = T(:,c(['conv_' nm]));  sm = T(:,c(['same_' nm]));  gs = T(:,c(['gs_' nm]));
s = sprintf('yes %d, other %d (of which ground state %d), no %d', sum(cv == 1 & sm == 1), ...
            sum(cv == 1 & sm == 0), sum(cv == 1 & sm == 0 & gs == 1), sum(cv == 0));
end

% ======================================================================
function [lam,u,ok,nfact,eta] = bnewton_from(H,h,d,nl,u,lam,maxit,normH,tol)
% Newton's method (bordered, undamped) as nnni_bnewton, but from a given
% (u, lambda) instead of the Rayleigh quotient (ablation of part B).
u = u/sqrt(h^d*(u'*u));  ok = false;  nfact = 0;
for k = 1:maxit
  r = nnni_loop_res(H,nl,u,lam);  c = 0.5*(h^(-d) - u'*u);
  J = nnni_loop_jac(H,nl,u,lam);
  W = J\[-r, u];  nfact = nfact + 1;
  w = W(:,1); q = W(:,2);
  dlam = (c - u'*w)/(u'*q);  du = w + dlam*q;
  if any(~isfinite(du)) || ~isfinite(dlam), break; end
  u = u + du;  lam = lam + dlam;
  et = nnni_loop_eta(H,nl,u,lam,normH);
  if et < tol && (abs(dlam) <= sqrt(tol)*(1+abs(lam)) || et < tol/100), ok = true; break; end
end
eta = nnni_loop_eta(H,nl,u,lam,normH);
if all(isfinite(u)), u = u/sqrt(h^d*(u'*u)); end
end
function f = flipfrac(u, phi, h, d)
if ~all(isfinite(u)), f = NaN; return; end
phin = phi/(sqrt(h^d)*norm(phi));
sg = abs(u) > 1e-8*max(abs(u));  s = sign(u'*phin);  if s == 0, s = 1; end
f = mean(sign(s*u(sg)) ~= sign(phin(sg)));
end
function nl = gpe(G)
nl.p = @(v) G*v.^3;  nl.dp = @(v) 3*G*v.^2;  nl.f0 = 0;
end
function R = rc(u,H), if all(isfinite(u)), R = nnni_rcount(u,H,1e-8); else, R = NaN; end, end
function s = cvs(ok,same)
if isnan(ok), s = '--'; elseif ~ok, s = 'no'; elseif same, s = 'yes'; else, s = 'oth'; end
end
function s = ns(x), if isnan(x), s = '--'; else, s = sprintf('%d',x); end, end
function v = getopt(s, f, v)
if isfield(s, f), v = s.(f); end
end
