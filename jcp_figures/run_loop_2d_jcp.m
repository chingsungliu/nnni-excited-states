function res = run_loop_2d_jcp(opt)
% RUN_LOOP_2D  The 2D results of the paper with the N-NNI re-partition
% outer loop (nnni_loop_solve, "C2_1").  Set-up, phi_K, sizes and figure
% mirror matlab_v124/run_v124_2d; only the solver changes.
%
%   G  tab:gpe2D (isotropic trap, N = 128, Gamma = 0.1, 1, 10, K = 0..4) and
%      fig:nodal (Gamma = 1, nodal_states_loop.pdf); phi_K and lamt from the
%      symmetry sectors exactly as run_v124_2d (v105_sym_basis,
%      v105_sector_eig, same order of the linear states).  No re-signing,
%      no pinwheel rule.  The pair checks of run_v124_2d are printed.
%   A  tab:robust, N-NNI columns (anisotropic trap gamma = [1 1.3], N = 128,
%      K = 1, Gamma = 1..800): lambda_ref, Inner+Newton, time (one thread;
%      from the given phi_1: all outer iterations).  phi_1 from the four
%      parity sectors.  Inner histories (theta, lambda, delta) of every
%      outer iteration at Gamma = 1 and 800.
%   P  tab:robust, plain and damped bordered Newton columns, from phi_1 with
%      the rules of matlab_v102/run_v105_robust_v106 (paper v123/v124):
%      lambda = Rayleigh quotient, stop at eta < 1e-14 or after 80 steps
%      (or a non-finite step).  Conv. = yes (converged, |lambda -
%      lambda_N-NNI| < 1e-8 and R = 2), other (converged otherwise), no.
%      Damped: backtracking on ||F||, t >= 2^-10.  No continuation.
%      Needs part A in the same call (lambda of N-NNI); runs A if missing.
%
% Solver: nnni_loop_solve (partition of u, cut-coupling W of u at every
% outer iteration, inner tol 1e-12, maxit 200, one bordered Newton step,
% tol = 1e-14, maxout = 30, polish only on a stall below 1e-12),
% R = nnni_rcount(u_ref,H,1e-8), mt = def:Kth match with phi_K.
%
% Usage (MATLAB R2022a; log, .mat and figure in the current folder):
%   run_loop_2d                       % parts G, A, P
%   run_loop_2d(struct('parts','GA'))
% Options: parts ('GAP'), N (128), L (8), Gammas ([0.1 1 10]),
%   Gammas_r ([1 10 50 100 200 400 800]), maxit_newton (80), fig (true),
%   cert (true), W0 ('cut' or 'robin': eq:W at k = 0), threads1 (true), log ('nnni_loop_2d.txt'), mat ('nnni_loop_2d.mat').
if nargin < 1, opt = struct(); end
here = fileparts(mfilename('fullpath'));  addpath(here);  addpath(fileparts(here));
isoct = exist('OCTAVE_VERSION','builtin') > 0;
if isoct, addpath(fullfile(fileparts(here),'octave_shim')); end
parts = getopt(opt,'parts','GAP');
if any(parts == 'P') && ~any(parts == 'A'), parts = [parts 'A']; end
N = getopt(opt,'N',128);  L = getopt(opt,'L',8);
logf = getopt(opt,'log','run_loop_2d_jcp.txt');  matf = getopt(opt,'mat','run_loop_2d_jcp.mat');
if ~isempty(logf), if exist(logf,'file'), delete(logf); end, diary(logf); diary on; end
fprintf('run_loop_2d start: %s\n', datestr(now));
if isoct, fprintf('platform: Octave %s (numbers for checking only)\n', version);
else
  fprintf('platform: MATLAB %s\n', version);
  if getopt(opt,'threads1',true), maxNumCompThreads(1); end
  fprintf('maxNumCompThreads = %d\n', maxNumCompThreads);
end
par = struct('tol_inner',1e-12,'maxit',200,'tol',1e-14,'tolS',1e-12,'maxout',30,'tau',100*eps, ...
             'tau_blk',1e-8,'tol_stall',1e-12,'npolish',3,'W0',getopt(opt,'W0','robin'),'cert',getopt(opt,'cert',true));
fprintf('nnni_loop_solve: tol = %g (eq:eta), maxout = %d, inner tol = %g, maxit = %d, W at k = 0: %s (cut = cut coupling at every k; robin = eq:W at k = 0 only)\n', ...
        par.tol, par.maxout, par.tol_inner, par.maxit, par.W0);
d = 2;  res = struct();
if isoct, wid = {'Octave:singular-matrix','Octave:nearly-singular-matrix'};
else, wid = {'MATLAB:singularMatrix','MATLAB:nearlySingularMatrix'}; end
wst = cell(size(wid));
for w = 1:numel(wid), wst{w} = warning('query', wid{w}); warning('off', wid{w}); end

% ======================= G: tab:gpe2D + fig:nodal =======================
if any(parts == 'G')
  [H,h] = nnni_build(d,N,L,[]);  x = -L + (1:N)'*h;
  fprintf('\n=== tab:gpe2D (N-NNI loop): 2D isotropic, N = %d, L = %g ===\n', N, L);
  secname = {'ee+','oe','eo','ee-','oo+','oo-'};
  secpat  = {'ee','oe','eo','ee','oo','oo'};
  secswap = [1 0 0 -1 1 -1];
  nsec = numel(secname);  Qs = cell(1,nsec);  Phis = cell(1,nsec);  lst = [];
  for s = 1:nsec
    Qs{s} = v105_sym_basis(N, secpat{s}, secswap(s));
    [mu, Phis{s}, pos] = v105_sector_eig(H, Qs{s}, 3);
    if ~pos, fprintf('WARNING: Perron vector of sector %s is not positive\n', secname{s}); end
    lst = [lst; mu(:), s*ones(numel(mu),1), (1:numel(mu))'];  %#ok<AGROW>
  end
  [~,o] = sort(lst(:,1));  lst = lst(o,:);
  gap = [inf; diff(lst(:,1))] > 1e-10*max(1,abs(lst(:,1)));
  gid = cumsum(gap);
  lst = sortrows([gid lst(:,2) lst(:,3) lst(:,1)], [1 2 3]);   % [tie group, sector, index, mu]
  expect = {'ee+',1; 'oe',1; 'eo',1; 'ee+',2; 'ee-',1};
  for K = 0:4
    if ~strcmp(secname{lst(K+1,2)}, expect{K+1,1}) || lst(K+1,3) ~= expect{K+1,2}
      error('run_loop_2d: unexpected order of the linear states at K=%d', K);
    end
  end
  rows = struct('K',{},'s',{},'phi',{},'lamt',{},'Rphi',{});
  for K = 0:4
    s = lst(K+1,2);  phi = Phis{s}(:, lst(K+1,3));
    rows(end+1) = struct('K',K,'s',s,'phi',phi,'lamt',lst(K+1,4),'Rphi',nnni_rcount(phi,H,1e-8)); %#ok<AGROW>
  end
  res.G = [];  Ufig = {};  lamfig = [];
  for G = getopt(opt,'Gammas',[0.1 1 10])
    nl = gpe(G);
    fprintf('\n---- Gamma = %g ----\n', G);  hdr2();
    U = cell(1,5);  lam = zeros(1,5);
    for r = 1:5
      t0 = tic;  o = nnni_loop_solve(H,h,d,nl,rows(r).K,rows(r).phi,rows(r).lamt,par);  tt = toc(t0) - o.t_cert;
      Q = Qs{rows(r).s};  sd = norm(o.uref - Q*(Q'*o.uref))/norm(o.uref);
      prow2(G, rows(r).K, secname{rows(r).s}, rows(r).Rphi, o, sd, tt);
      U{r} = o.uref;  lam(r) = o.lamref;
      res.G = [res.G; G rows(r).K rows(r).Rphi rowv(o) sd tt];
    end
    U1 = reshape(U{2},N,N);  PU1 = flipud(U1.');
    dP = sqrt(h^d)*min(norm(U{3}-PU1(:)), norm(U{3}+PU1(:)));
    U4 = reshape(U{5},N,N);  SU4 = U4.';
    fprintf('pair K=1,2: |lam_1-lam_2| = %.2e, h*||u_2 - P u_1|| = %.2e;  K=4: ||u + S u||/||u|| = %.2e\n', ...
            abs(lam(2)-lam(3)), dP, norm(U{5}+SU4(:))/norm(U{5}));
    if abs(G-1) < 1e-12, Ufig = U;  lamfig = lam; end
  end
  res.Gcols = [{'Gamma','K','Rphi'}, colnames(), {'symdef','time'}];
  if getopt(opt,'fig',true) && ~isempty(Ufig)
    try, plot_nodal(Ufig, lamfig, H, x, N, 1e-8, pwd, 1, isoct);
    catch ME, fprintf('figure FAILED: %s\n', ME.message); end
  end
end

% ======================= A: tab:robust (N-NNI columns) =======================
if any(parts == 'A')
  gamma = [1 1.3];  K = 1;
  [H,h] = nnni_build(d,N,L,gamma);
  fprintf('\n=== tab:robust (N-NNI loop columns): trap (x^2+(1.3y)^2)/2, N = %d, K = 1 ===\n', N);
  secname = {'ee','oe','eo','oo'};  lst = [];  Phis = cell(1,4);
  for s = 1:4
    Q = v105_sym_basis(N, secname{s});
    [mu, Phis{s}] = v105_sector_eig(H, Q, 3);
    lst = [lst; mu(:), s*ones(numel(mu),1), (1:numel(mu))'];  %#ok<AGROW>
  end
  [~,o] = sort(lst(:,1));  lst = lst(o,:);
  fprintf('phi_1: sector %s #%d, lamt = %.10f\n', secname{lst(K+1,2)}, lst(K+1,3), lst(K+1,1));
  phi = Phis{lst(K+1,2)}(:, lst(K+1,3));  lamt = lst(K+1,1);
  res.A = [];  hdr2();  lamA = [];
  for G = getopt(opt,'Gammas_r',[1 10 50 100 200 400 800])
    nl = gpe(G);
    t0 = tic;  o = nnni_loop_solve(H,h,d,nl,K,phi,lamt,par);  tt = toc(t0) - o.t_cert;
    prow2(G, K, secname{lst(K+1,2)}, nnni_rcount(phi,H,1e-8), o, NaN, tt);
    fprintf('      table: lambda_ref = %.6f, Inner+Newton = %d+%d, time = %.2f s (outer = %d)\n', ...
            o.lamref, o.inner, o.newton, tt, o.outer);
    if G == 1 || G == 800
      for k = 1:numel(o.ihist)
        hs = o.ihist{k};  dl = hs.delta(:);
        fprintf('      outer k = %d inner history: theta = %s\n', k-1, mat2str(hs.theta(:)',3));
        fprintf('        lambda^(l) - lambda^(l-1) = %s\n', mat2str(diff(hs.lam(:))',3));
        fprintf('        delta^(l) = %s\n', mat2str(dl',3));
        if numel(dl) >= 2
          fprintf('        log(delta^(l+1))/log(delta^(l)) = %s\n', mat2str((log(dl(2:end))./log(dl(1:end-1)))',3));
        end
      end
    end
    res.A = [res.A; G rowv(o) tt];  lamA = [lamA; G o.lamref o.conv && o.R == K+1];  %#ok<AGROW>
  end
  res.Acols = [{'Gamma'}, colnames(), {'time'}];
end

% ======================= P: tab:robust (plain / damped Newton) =======================
if any(parts == 'P')
  maxitN = getopt(opt,'maxit_newton',80);
  normH = sqrt(norm(H,1)*norm(H,inf));
  fprintf('\n=== tab:robust (plain / damped bordered Newton from phi_1, lambda = RQ, eta < 1e-14 or %d steps) ===\n', maxitN);
  fprintf('%5s %9s | %11s %4s %8s %3s %4s %2s | %11s %4s %8s %3s %4s %4s %2s | %7s %7s\n', 'Gamma','lam0', ...
    'lambda','R','eta','st','conv','mt', 'lambda','R','eta','st','bt','conv','mt','t_pl','t_dmp');
  res.P = [];
  for G = getopt(opt,'Gammas_r',[1 10 50 100 200 400 800])
    nl = gpe(G);  ln = lamA(lamA(:,1) == G, 2);  okn = lamA(lamA(:,1) == G, 3);
    if isempty(ln), ln = NaN; okn = 0; end
    tp = tic;  [lp,up,okp,fp,ep,~,lam0] = nnni_bnewton(H,h,d,nl,phi,maxitN,false,normH,1e-14);  tp = toc(tp);
    td = tic;  [ld,ud,okd,fd,ed,bd]     = nnni_bnewton(H,h,d,nl,phi,maxitN,true, normH,1e-14);  td = toc(td);
    Rp = rc(up,H);  Rd = rc(ud,H);
    mp = all(isfinite(up)) && nnni_match(up,phi,H);  md = all(isfinite(ud)) && nnni_match(ud,phi,H);
    sp = okp && okn && abs(lp-ln) < 1e-8 && Rp == K+1;
    sd = okd && okn && abs(ld-ln) < 1e-8 && Rd == K+1;
    fprintf('%5g %9.4f | %11.6f %4s %8.1e %3d %4s %2d | %11.6f %4s %8.1e %3d %4d %4s %2d | %7.2f %7.2f\n', ...
      G, lam0, lp, ns(Rp), ep, fp, cv(okp,sp), mp, ld, ns(Rd), ed, fd, bd, cv(okd,sd), md, tp, td);
    res.P = [res.P; G lam0 lp Rp ep fp okp sp mp ld Rd ed fd bd okd sd md tp td];
  end
  res.Pcols = {'Gamma','lam0','lam_plain','R_plain','eta_plain','steps_plain','conv_plain','same_plain','match_plain', ...
               'lam_damped','R_damped','eta_damped','steps_damped','backtracks','conv_damped','same_damped','match_damped', ...
               't_plain','t_damped'};
  fprintf(['conv: yes = eta < 1e-14 and same state as N-NNI (|dlambda| < 1e-8, R = 2);\n' ...
           '      oth = converged to a different state; no = not converged.  st = steps\n' ...
           '      (factorizations), bt = backtracking halvings in total, mt = def:Kth match with phi_1.\n']);
end

for w = 1:numel(wid), warning(wst{w}.state, wid{w}); end
fprintf(['\nColumns: R(phi) = nnni_rcount(phi_K,H,1e-8); R0 = blocks at k = 0; nZ = |Z| at k = 0;\n' ...
         'out = outer iterations; inn = inner steps (all outer iterations); Nwt = bordered Newton steps\n' ...
         'in total (table column "Newton"); pol = polish steps (in Nwt); eta_hat / eta_1 = first inner\n' ...
         'output / after the first Newton step; gap0 = lambda^(0) - (lamt + f(0)), lf = first l with\n' ...
         'lambda^(l) > lamt + f(0), mono, minm = min_i h^2|v_i|^2: first inner phase; mt = def:Kth match\n' ...
         'with phi_K; cv = eta_ref < tol; symdef = distance of u_ref from the sector of phi_K;\n' ...
         'time = whole solve from phi_K (certificate eigs excluded).\n']);
fprintf('\nrun_loop_2d end: %s\n', datestr(now));
if ~isempty(matf), save(matf, 'res'); end
if ~isempty(logf), diary off; end
end

% ======================================================================
function nl = gpe(G)
nl.p = @(v) G*v.^3;  nl.dp = @(v) 3*G*v.^2;  nl.f0 = 0;
end
function c = colnames()
c = {'R0','nZ','R','lamref','lamhat','etahat','eta1','etaref','newton','steps','inner','ndamped', ...
     'gap0','lfirst','mono','minmass','relres','t_setup','t_inner','t_outer','outer','npolish','fact', ...
     'match','conv','t_total'};
end
function r = rowv(o)
r = [o.R0 o.nZ o.R o.lamref o.lamhat o.etahat o.eta1 o.etaref o.newton o.steps o.inner o.ndamped ...
     o.gap0 o.lfirst o.mono o.minmass o.relres o.t_setup o.t_inner o.t_outer o.outer o.npolish o.fact ...
     o.match o.conv o.t_total];
end
function hdr2()
fprintf('%6s %2s %4s %4s %3s %5s %3s | %12s %10s %10s %10s %3s %3s %4s %4s %3s | %9s %3s %4s %9s %8s | %2s %2s %8s %6s\n', ...
  'Gamma','K','sect','Rphi','R0','nZ','R','lam_ref','eta_hat','eta_1','eta_ref','out','Nwt','inn','damp','pol', ...
  'gap0','lf','mono','minm','relres','mt','cv','symdef','time');
end
function prow2(G, K, sec, Rphi, o, sd, tt)
fprintf('%6g %2d %4s %4d %3d %5d %3d | %12.7f %10.3e %10.3e %10.3e %3d %3d %4d %4d %3d | %9.1e %3s %4d %9.2e %8.1e | %2d %2d %8.1e %6.2f\n', ...
  G, K, sec, Rphi, o.R0, o.nZ, o.R, o.lamref, o.etahat, o.eta1, o.etaref, o.outer, o.newton, o.inner, o.ndamped, ...
  o.npolish, o.gap0, ns(o.lfirst), o.mono, o.minmass, o.relres, o.match, o.conv, sd, tt);
pohist(o);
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
function R = rc(u,H), if all(isfinite(u)), R = nnni_rcount(u,H,1e-8); else, R = NaN; end, end
function s = cv(ok,same)
if ~ok, s = 'no'; elseif same, s = 'yes'; else, s = 'oth'; end
end
function v = getopt(s, f, v)
if isfield(s, f), v = s.(f); end
end

function plot_nodal(Uc, lam, H, x, N, tau, outdir, G, isoct)
% layout and fonts of matlab_v124/run_v124_2d/plot_nodal (top: u_ref; bottom: nodal domains)
nk = numel(Uc);  U = cell(1,nk);  P = cell(1,nk);  Rf = zeros(1,nk);
for j = 1:nk
  u = Uc{j};  [~,mi] = max(abs(u));  u = u*sign(u(mi));
  [Rf(j),comp] = nnni_rcount(u, H, tau);
  U{j} = reshape(u,[N N]);  P{j} = reshape(comp,[N N]);
end
cmax = max(cellfun(@(A) max(abs(A(:))), U));
fh = figure('Units','inches','Position',[1 1 8 3.6],'Color','w','Visible','off');
fs = 13;   % font size at 8 in width; about 8 pt at 0.8 of the SIAM text width
set(fh,'DefaultAxesFontSize',fs,'DefaultTextFontSize',fs,'DefaultColorbarFontSize',fs-2,'DefaultAxesTitleFontWeight','normal');
useTL = exist('tiledlayout','file') || exist('tiledlayout','builtin');
if useTL, tiledlayout(2, nk, 'TileSpacing','compact', 'Padding','compact'); end
for j = 1:nk
  if useTL, ax = nexttile(j); else, ax = subplot(2,nk,j); end
  imagesc(x, x, U{j}.'); set(ax,'YDir','normal'); axis image; xlim(ax,[-5 5]); ylim(ax,[-5 5])
  set(ax,'XTick',[],'YTick',[]);
  colormap(ax, redblue_(256)); caxis(ax, [-cmax cmax]);
  title({sprintf('K = %d', j-1), sprintf('\\lambda = %.4f', lam(j))});
  if j == nk, colorbar(ax); end
end
for j = 1:nk
  if useTL, ax = nexttile(nk+j); else, ax = subplot(2,nk,nk+j); end
  imagesc(x, x, P{j}.'); set(ax,'YDir','normal'); axis image; xlim(ax,[-5 5]); ylim(ax,[-5 5])
  set(ax,'XTick',[],'YTick',[]);
  R = Rf(j);  cmap = [1 1 1; lines(max(R,1))];
  colormap(ax, cmap(1:R+1,:)); caxis(ax, [-0.5 R+0.5]);
  title(sprintf('R = %d', R));
end
pdfpath = fullfile(outdir, 'nodal_states_jcp.pdf');  pngpath = fullfile(outdir, 'nodal_states_jcp.png');
drawnow;
if ~isoct && (exist('exportgraphics','file') || exist('exportgraphics','builtin'))
  exportgraphics(fh, pdfpath, 'ContentType', 'vector');  exportgraphics(fh, pngpath, 'Resolution', 300);
else
  set(fh,'PaperPositionMode','auto');  print(fh, pngpath, '-dpng', '-r150');
  try, print(fh, pdfpath, '-dpdf'); catch, end
end
close(fh);
fprintf('Fig. nodal (Gamma = %g): R = %s; wrote %s\n', G, mat2str(Rf), pdfpath);
end
function c = redblue_(m)
b = [0.14 0.44 0.64]; w = [1 1 1]; r = [0.75 0.22 0.17];
h1 = floor(m/2);  t1 = linspace(0,1,h1)'; t2 = linspace(0,1,m-h1)';
c = [b + t1.*(w-b); w + t2.*(r-w)];
end
