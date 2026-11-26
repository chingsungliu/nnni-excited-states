function res = run_loop_1d(opt)
% RUN_LOOP_1D  Every 1D table of the paper with the N-NNI re-partition
% outer loop (nnni_loop_solve, "C2_1"): tab:1drate (K = 1 and K = 2),
% tab:1dcoverage, tab:1dhighK and the 1D rows of tab:cost.
% Set-up, phi_K, problem sizes and printed tables mirror
% matlab_v124/run_v124_1d; only the solver changes.
%
% Pipeline per case:
%   1) H = nnni_build(1,N,8,gam): trap V = x^2/2 (gam = 1) or no trap (gam = 0);
%   2) phi_K, lamt: trap -> eigs of H at shift 0 with the seeded start of
%      run_v108_1d/run_v124_1d (MATLAB RandStream mt19937ar seed 1); no
%      trap -> the exact discrete eigenvector sin((K+1)*pi*j/(N+1));
%   3) nnni_loop_solve: outer loop from u = phi_K: partition of u (Z =
%      {|u| <= 100 eps max|u|}, islands <= 1e-8 max into Z), cut-coupling W
%      of u, inner N-NNI (tol_inner 1e-12, maxit 100 as run_v124_1d), ONE
%      bordered Newton step; stop at eta < 1e-14 (tol of the paper) or
%      after 30 outer iterations; polish (<= 3 Newton steps) only on a stall
%      below 1e-12.  LogSE: tau = 0 (Z = exact zeros), as in run_v124_1d.
%      MGPE: nnni_inner_mgpe (block D(H_i v_i^2)) and the full MGPE
%      residual/Jacobian in the Newton step.
%   4) R = nnni_rcount(u_ref,H,1e-8); match = def:Kth check vs phi_K.
%
% Table columns: eta_hat and eta_1 refer to the FIRST outer iteration
% (inner output from phi_K, and after its Newton step); |dlam| and du
% compare that first inner output with u_ref; Nwt = total bordered Newton
% steps (one per outer iteration + polish); inn = total inner steps;
% out = outer iterations.  The certificate columns (thr, gap0, lf, mono,
% minm) are those of the first inner phase w.r.t. lamt + f(0), as in
% run_v124_1d; the per-outer certificate (mu = max_i lambda_min(M_i) +
% f(0)) is in the outer history lines ("ohist").
%
% Usage (MATLAB R2022a; log in the current folder):
%   run_loop_1d                         % parts R, C, H, T
%   run_loop_1d(struct('parts','C'))    % tab:1dcoverage only
% Options: parts ('RCHT'), Krate ([1 2]), Nrate ([4096 16384 65536 262144 1048576]),
%   N (262144), Ks ([1 2 3]), Ksh ([1 5 10 20 50 100]), models (1:5),
%   Ncost ([262144 1048576]), nrep (3), maxit (100), maxout (30), cert (true), W0 ('cut' or 'robin': eq:W at k = 0),
%   ohist (true: print the outer history of every row), threads1 (true),
%   log ('nnni_loop_1d.txt'), mat ('nnni_loop_1d.mat').
if nargin < 1, opt = struct(); end
here = fileparts(mfilename('fullpath'));  addpath(here);
isoct = exist('OCTAVE_VERSION','builtin') > 0;
if isoct, addpath(fullfile(here,'octave_shim')); end
parts = getopt(opt,'parts','RCHT');
logf = getopt(opt,'log','nnni_loop_1d.txt');  matf = getopt(opt,'mat','nnni_loop_1d.mat');
if ~isempty(logf), if exist(logf,'file'), delete(logf); end, diary(logf); diary on; end
fprintf('run_loop_1d start: %s\n', datestr(now));
if isoct, fprintf('platform: Octave %s (numbers for checking only)\n', version);
else
  fprintf('platform: MATLAB %s\n', version);
  if getopt(opt,'threads1',true), maxNumCompThreads(1); end
  fprintf('maxNumCompThreads = %d\n', maxNumCompThreads);
end
cfg.par = struct('tol_inner',1e-12,'maxit',getopt(opt,'maxit',100),'tol',1e-14,'tolS',1e-12, ...
                 'maxout',getopt(opt,'maxout',30),'tau',100*eps,'tau_blk',1e-8, ...
                 'tol_stall',1e-12,'npolish',3,'W0',getopt(opt,'W0','robin'),'cert',getopt(opt,'cert',true));
cfg.isoct = isoct;  cfg.ohist = getopt(opt,'ohist',true);
fprintf('nnni_loop_solve: tol = %g (eq:eta), maxout = %d, inner tol = %g, maxit = %d, W at k = 0: %s (cut = cut coupling at every k; robin = eq:W at k = 0 only)\n', ...
        cfg.par.tol, cfg.par.maxout, cfg.par.tol_inner, cfg.par.maxit, cfg.par.W0);
if isoct, wid = {'Octave:singular-matrix','Octave:nearly-singular-matrix'};
else, wid = {'MATLAB:singularMatrix','MATLAB:nearlySingularMatrix'}; end
wst = cell(size(wid));
for w = 1:numel(wid), wst{w} = warning('query', wid{w}); warning('off', wid{w}); end
L = 8;  mnames = {'GPE','saturable','LogSE','cubic-quintic','MGPE (box)'};
res = struct();  res.cols = colnames();

% ---------------- tab:1drate ----------------
if any(parts == 'R')
  res.R = [];
  for Kr = getopt(opt,'Krate',[1 2])
  fprintf('\n######## tab:1drate: trapped GPE, K = %d, Gamma = 1 (N-NNI loop) ########\n', Kr);
  hdr();  y = [];
  for N = getopt(opt,'Nrate',[4096 16384 65536 262144 1048576])
    o = solve1d(N, L, 1, model(1,1), Kr, cfg);
    prow('GPE', N, o, cfg);  y = [y; rowv(N,1,o)];
  end
  Nn = y(:,1);
  ordline('eta_hat', y(:,col('etahat')), Nn);
  ordline('eta_1', y(:,col('eta1')), Nn);
  ordline('|lamhat-lam_ref|', y(:,col('dlam')), Nn);
  ordline('h^.5|uhat-u_ref|', y(:,col('du')), Nn);
  if size(y,1) > 1
    ordline('lam_ref (vs finest)', abs(y(1:end-1,col('lamref'))-y(end,col('lamref'))), Nn(1:end-1));
  end
  res.R = [res.R; y];
  end
end

% ---------------- tab:1dcoverage ----------------
if any(parts == 'C')
  N = getopt(opt,'N',262144);
  fprintf('\n######## tab:1dcoverage: five models, Gamma = 1, N = %d (N-NNI loop) ########\n', N);
  hdr();  res.C = [];
  for m = getopt(opt,'models',1:5)
    gam = double(m <= 4);                       % MGPE untrapped
    for K = getopt(opt,'Ks',[1 2 3])
      o = solve1d(N, L, gam, model(m,1), K, cfg);
      prow(mnames{m}, N, o, cfg);  res.C = [res.C; rowv(N,m,o)];
    end
  end
end

% ---------------- tab:1dhighK ----------------
if any(parts == 'H')
  N = getopt(opt,'N',262144);
  fprintf('\n######## tab:1dhighK: untrapped GPE, Gamma = 10, N = %d (N-NNI loop) ########\n', N);
  hdr();  res.H = [];
  for K = getopt(opt,'Ksh',[1 5 10 20 50 100])
    o = solve1d(N, L, 0, model(1,10), K, cfg);
    prow('GPE box', N, o, cfg);  res.H = [res.H; rowv(N,1,o)];
  end
end

% ---------------- tab:cost, 1D rows ----------------
if any(parts == 'T')
  nrep = getopt(opt,'nrep',3);
  fprintf('\n######## tab:cost 1D rows: trapped GPE, K = 1, Gamma = 1, median of %d runs (N-NNI loop, no certificate) ########\n', nrep);
  fprintf('%9s | %8s %8s %8s %8s | %5s %4s %4s\n','N','setup','inner','refine','total','inner','Nwt','out');
  res.T = [];
  for N = getopt(opt,'Ncost',[262144 1048576])
    tt = zeros(nrep,4);
    for r = 1:nrep
      [o, tm] = cost1d(N, L, model(1,1), 1, cfg);
      tt(r,:) = tm;
    end
    md = median(tt,1);
    fprintf('%9d | %8.2f %8.2f %8.2f %8.2f | %5d %4d %4d\n', N, md, o.inner, o.newton, o.outer);
    res.T = [res.T; N md o.inner o.newton o.outer];
  end
  fprintf(['setup = assembly of H + eigs; inner = partition + cut-coupling W + inner phases\n' ...
           '(all outer iterations); refine = bordered Newton steps (all outer iterations);\n' ...
           'total = all of these (wall clock of the case).\n']);
end

for w = 1:numel(wid), warning(wst{w}.state, wid{w}); end
fprintf(['\nColumns: R0 = number of blocks at k = 0, nZ = |Z| at k = 0, out = outer iterations,\n' ...
         'inn = inner steps (all outer iterations), damp = inner steps with theta < 1, Nwt = bordered\n' ...
         'Newton steps in total (table column "Newton"), pol = polish steps (in Nwt), eta_hat / eta_1 =\n' ...
         'eta of the first inner output / after the first Newton step, |dlam| = |lamhat - lam_ref|,\n' ...
         'du = h^.5|uhat - u_ref| (first inner output), thr = lamt + f(0), gap0 = lambda^(0) - thr,\n' ...
         'lf = first l with lambda^(l) > thr, mono = lambda^(l) strictly increasing, minm = min_i\n' ...
         'h|v_i|^2 of the first inner output, relres = ||M_i|phi_i| - lamt|phi_i|||/.. at k = 0 (cut W\n' ...
         'versus eq:W), mt = def:Kth match with phi_K, cv = eta_ref < tol.\n' ...
         'ohist: k R nZ inn | lam0 mu gap0 lf | eta_hat -> eta (after Newton) | lam | nflip | sigma = lam - lamhat.\n']);
fprintf('\nrun_loop_1d end: %s\n', datestr(now));
if ~isempty(matf), save(matf, 'res'); end
if ~isempty(logf), diary off; end
end

% ======================================================================
function nl = model(m, G)
switch m
  case 1, nl.p = @(v) G*v.^3;                      nl.dp = @(v) 3*G*v.^2;           nl.f0 = 0;
  case 2, nl.p = @(v) G*(1 - 1./(1 + v.^2)).*v;    nl.dp = @(v) G*(1 - 1./(1+v.^2) + 2*v.^2./(1+v.^2).^2);  nl.f0 = 0;
  case 3, nl.p = @(v) G*log(v.^2).*v;              nl.dp = @(v) G*(log(v.^2) + 2);   nl.f0 = -Inf;
          nl.tau = 0;    % log is singular at 0: Z = exact zeros only (outside Theorem R)
  case 4, nl.p = @(v) G*v.^3 + v.^5;               nl.dp = @(v) 3*G*v.^2 + 5*v.^4;   nl.f0 = 0;   % beta = 1
  case 5, nl.G = G;  nl.al = 0.1;  nl.f0 = 0;  nl.mgpe = true;
end
if ~isfield(nl,'mgpe'), nl.mgpe = false; end
end

function [phi, lamK, t_eig, H, h] = linear1d(N, L, gam, K, isoct)
t0 = tic;
[H,h] = nnni_build(1,N,L,gam);  n = size(H,1);
if gam == 0
  j = (1:N)';  phi = sin((K+1)*pi*j/(N+1));
  lamK = (1 - cos((K+1)*pi/(N+1)))/h^2;
else
  if ~isoct
    rs = RandStream('mt19937ar','Seed',1);  op.v0 = randn(rs,n,1);
  else
    randn('seed',1);  op.v0 = randn(n,1);                %#ok<RAND> Octave stand-in
  end
  op.v0 = op.v0/norm(op.v0);  op.p = min(n, 2*(K+1)+40);  op.tol = 1e-13;
  [Phi,Dg] = eigs(H, K+1, 0, op);
  [dg,ord] = sort(diag(Dg),'ascend');  Phi = Phi(:,ord);
  phi = Phi(:,K+1);  lamK = dg(K+1);
end
t_eig = toc(t0);
end

function o = solve1d(N, L, gam, nl, K, cfg)
[phi, lamK, t_eig, H, h] = linear1d(N, L, gam, K, cfg.isoct);
par = cfg.par;  if isfield(nl,'tau'), par.tau = nl.tau; end
o = nnni_loop_solve(H, h, 1, nl, K, phi, lamK, par);
o.t_eig = t_eig;  o.N = N;
o.eres = norm(H*phi - lamK*phi)/norm(phi);
o = rmfield(o, {'uref','uhat'});
end

function [o, tm] = cost1d(N, L, nl, K, cfg)
t0 = tic;
[phi, lamK, t_eig, H, h] = linear1d(N, L, 1, K, cfg.isoct);
par = cfg.par;  par.cert = false;
o = nnni_loop_solve(H, h, 1, nl, K, phi, lamK, par);
ttot = toc(t0) - o.t_cert;      % rcount/match of the result excluded
tm = [t_eig, o.t_setup + o.t_inner, o.t_outer, ttot];
end

function c = colnames()
c = {'N','model','K','R','lamref','etahat','eta1','etaref','newton','steps','inner','ndamped', ...
     'dlam','du','lamt','thr','gap0','lfirst','mono','lamhat','minmass','R0','nZ','nsmall','relres', ...
     't_eig','t_setup','t_inner','t_outer','outer','npolish','fact','match','conv','t_total','t_cert'};
end
function j = col(name), j = find(strcmp(colnames(), name)); end
function r = rowv(N, m, o)
r = [N m o.K o.R o.lamref o.etahat o.eta1 o.etaref o.newton o.steps o.inner o.ndamped ...
     o.dlam o.du o.lamt o.thr o.gap0 o.lfirst o.mono o.lamhat o.minmass o.R0 o.nZ o.nsmall o.relres ...
     o.t_eig o.t_setup o.t_inner o.t_outer o.outer o.npolish o.fact o.match o.conv o.t_total o.t_cert];
end
function hdr()
fprintf('%-13s %8s %3s %3s %13s %10s %10s %10s %3s %3s %4s %4s %3s %10s %10s | %12s %9s %3s %4s %9s | %3s %4s %8s %2s %2s %7s %7s\n', ...
  'model','N','K','R','lam_ref','eta_hat','eta_1','eta_ref','out','Nwt','inn','damp','pol','|dlam|','h^.5|du|', ...
  'thr','gap0','lf','mono','minm','R0','nZ','relres','mt','cv','t_inner','t_tot');
end
function prow(name, N, o, cfg)
fprintf('%-13s %8d %3d %3d %13.7f %10.3e %10.3e %10.3e %3d %3d %4d %4d %3d %10.3e %10.3e | %12.7f %9.1e %3s %4d %9.2e | %3d %4d %8.1e %2d %2d %7.2f %7.2f\n', ...
  name, N, o.K, o.R, o.lamref, o.etahat, o.eta1, o.etaref, o.outer, o.newton, o.inner, o.ndamped, o.npolish, ...
  o.dlam, o.du, o.thr, o.gap0, ns(o.lfirst), o.mono, o.minmass, o.R0, o.nZ, o.relres, o.match, o.conv, ...
  o.t_inner, o.t_total);
if cfg.ohist, pohist(o); end
end
function pohist(o)
oh = o.ohist;  c = @(nm) find(strcmp(o.ocols, nm));
for j = 1:size(oh,1)
  fprintf('      ohist %2d %4d %6d %3d | %+.6e %+.6e %+9.1e %3s | %8.1e -> %8.1e | %.12f | %d | %+.1e\n', ...
    oh(j,c('k')), oh(j,c('R')), oh(j,c('nZ')), oh(j,c('inner')), oh(j,c('lam0')), oh(j,c('mu')), ...
    oh(j,c('gap0')), ns(oh(j,c('lfirst'))), oh(j,c('etahat')), oh(j,c('eta')), oh(j,c('lam')), oh(j,c('nflip')), oh(j,c('sigma')));
end
fprintf('      stop: %s\n', o.why);
end
function s = ns(x), if isnan(x), s = '--'; else, s = sprintf('%d',x); end, end
function ordline(name, y, N)
h = 16./(N+1);  fprintf('successive orders of %s:', name);
for i = 2:numel(y), fprintf(' %.2f', log(y(i-1)/y(i))/log(h(i-1)/h(i))); end
fprintf('\n');
end
function v = getopt(s, f, v)
if isfield(s, f), v = s.(f); end
end
