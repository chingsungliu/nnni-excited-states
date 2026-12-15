function res = run_loop_3d_jcp(opt)
% RUN_LOOP_3D  The 3D results of the paper with the N-NNI re-partition
% outer loop (nnni_loop_solve, "C2_1").  Set-up, phi_K, sizes and figure
% mirror matlab_v124/run_v124_3d; only the solver changes.
%
%   A  tab:3daniso: N = 32, 64, Gamma = 1, K = 0..3; the K = 1 rows give the
%      3D rows of tab:cost (one thread): setup (assembly of H + eigs) |
%      inner (partition + cut W + inner phases, all outer iterations) |
%      refine (bordered Newton steps) | total.
%   B  fig:nodal3d: N = 48, K = 1, Gamma = 1 (writes nodal3d_loop.pdf/png).
%   C  Sec. 6.3 sentence: N = 32, Gamma = 10 and 100, K = 0..3.
% phi_K and lamt: eigs of H at shift 0 with the seeded start of
% run_v107_3d/run_v124_3d (MATLAB RandStream mt19937ar seed 1), trap
% gamma = [1 1.2 1.4].  Then nnni_loop_solve (tol_inner 1e-12, maxit 200,
% tol 1e-14, tolS 1e-12, maxout 30, polish only on a stall below 1e-12),
% R = nnni_rcount(u_ref,H,1e-8), mt = def:Kth match with phi_K.
% The certificate eigs (per-outer mu) is OFF by default here (opt.cert):
% at N = 64 it costs one extra factorization per block and outer
% iteration; it is excluded from the timings in any case.
%
% Usage (MATLAB R2022a; log, .mat and figure in the current folder):
%   run_loop_3d                                % A, B, C
%   run_loop_3d(struct('parts','A','Ns',32))
% Options: parts ('ABC'), Ns ([32 64]), Ks (0:3), Nfig (48), Gammas3 ([10 100]),
%   cert (false), W0 ('cut' or 'robin'), threads1 (true), fig (true), log ('nnni_loop_3d.txt'), mat ('nnni_loop_3d.mat').
if nargin < 1, opt = struct(); end
here = fileparts(mfilename('fullpath'));  addpath(here);  addpath(fileparts(here));
isoct = exist('OCTAVE_VERSION','builtin') > 0;
if isoct, addpath(fullfile(fileparts(here),'octave_shim')); end
parts = getopt(opt,'parts','ABC');  Ks = getopt(opt,'Ks',0:3);
logf = getopt(opt,'log','run_loop_3d_jcp.txt');  matf = getopt(opt,'mat','run_loop_3d_jcp.mat');
if ~isempty(logf), if exist(logf,'file'), delete(logf); end, diary(logf); diary on; end
fprintf('run_loop_3d start: %s\n', datestr(now));
if isoct, fprintf('platform: Octave %s (numbers for checking only)\n', version);
else
  fprintf('platform: MATLAB %s\n', version);
  if getopt(opt,'threads1',true), maxNumCompThreads(1); end
  fprintf('maxNumCompThreads = %d\n', maxNumCompThreads);
end
par = struct('tol_inner',1e-12,'maxit',200,'tol',1e-14,'tolS',1e-12,'maxout',30,'tau',100*eps, ...
             'tau_blk',1e-8,'tol_stall',1e-12,'npolish',3,'W0',getopt(opt,'W0','robin'),'cert',getopt(opt,'cert',false));
fprintf('nnni_loop_solve: tol = %g (eq:eta), maxout = %d, inner tol = %g, maxit = %d, W at k = 0: %s (cut = cut coupling at every k; robin = eq:W at k = 0 only), cert = %d\n', ...
        par.tol, par.maxout, par.tol_inner, par.maxit, par.W0, par.cert);
if isoct, wid = {'Octave:singular-matrix','Octave:nearly-singular-matrix'};
else, wid = {'MATLAB:singularMatrix','MATLAB:nearlySingularMatrix'}; end
wst = cell(size(wid));
for w = 1:numel(wid), wst{w} = warning('query', wid{w}); warning('off', wid{w}); end
L = 8;  gam = [1 1.2 1.4];  res = struct();

if any(parts == 'A')
  res.A = [];
  for N = getopt(opt,'Ns',[32 64])
    fprintf('\n=== tab:3daniso (N-NNI loop): N = %d, Gamma = 1 ===\n', N);  hdr3();
    for K = Ks
      [o, tm] = solve3d(N, L, gam, gpe(1), K, par, isoct);
      prow3(N, 1, o, tm);  res.A = [res.A; N 1 rowv(o) tm];
    end
  end
  fprintf('tab:cost 3D rows = the K = 1 rows above (setup, inner, refine, total).\n');
end
if any(parts == 'B')
  N = getopt(opt,'Nfig',48);
  fprintf('\n=== fig:nodal3d (N-NNI loop): N = %d, K = 1, Gamma = 1 ===\n', N);  hdr3();
  [o, tm, h] = solve3d(N, L, gam, gpe(1), 1, par, isoct, true);
  prow3(N, 1, o, tm);  res.B = [N 1 rowv(o) tm];
  if getopt(opt,'fig',true)
    try, plot_fig(o.uref, h, o.R, N, L, pwd, isoct);
    catch ME, fprintf('figure FAILED: %s\n', ME.message); end
  end
end
if any(parts == 'C')
  N = 32;  res.C = [];
  for G = getopt(opt,'Gammas3',[10 100])
    fprintf('\n=== Sec. 6.3 (N-NNI loop): N = %d, Gamma = %g ===\n', N, G);  hdr3();
    for K = Ks
      [o, tm] = solve3d(N, L, gam, gpe(G), K, par, isoct);
      prow3(N, G, o, tm);  res.C = [res.C; N G rowv(o) tm];
    end
  end
end
for w = 1:numel(wid), warning(wst{w}.state, wid{w}); end
res.cols = [{'N','Gamma'}, colnames(), {'setup','inner','refine','total'}];
fprintf(['\nColumns: R0 = blocks at k = 0, nZ = |Z| at k = 0, out = outer iterations, inn = inner\n' ...
         'steps (all outer iterations), Nwt = bordered Newton steps in total (table column "Newton"),\n' ...
         'pol = polish steps (in Nwt), eta_hat / eta_1 = first inner output / after the first Newton\n' ...
         'step, gap0 = lambda^(0) - (lamt + f(0)), lf = first l with lambda^(l) > lamt + f(0), mono,\n' ...
         'minm = min_i h^3|v_i|^2: first inner phase; mt = def:Kth match with phi_K; cv = eta_ref < tol;\n' ...
         'times: setup = H + eigs, inner = partition + cut W + inner phases, refine = Newton, total.\n']);
fprintf('\nrun_loop_3d end: %s\n', datestr(now));
if ~isempty(matf), save(matf, 'res'); end
if ~isempty(logf), diary off; end
end

% ======================================================================
function [o, tm, h] = solve3d(N, L, gam, nl, K, par, isoct, keepu)
if nargin < 8, keepu = false; end
t_all = tic;  t0 = tic;
[H,h] = nnni_build(3,N,L,gam);  n = size(H,1);
if ~isoct
  rs = RandStream('mt19937ar','Seed',1);  opts.v0 = randn(rs,n,1);
else
  randn('seed',1);  opts.v0 = randn(n,1);      %#ok<RAND> Octave stand-in
end
opts.v0 = opts.v0/norm(opts.v0);  opts.p = min(n, 2*(K+1)+40);  opts.tol = 1e-13;
[Phi,Dg] = eigs(H, K+1, 0, opts);
[dg,ord] = sort(diag(Dg),'ascend');  Phi = Phi(:,ord);
phi = Phi(:,K+1);  lamt = dg(K+1);
t_eig = toc(t0);
o = nnni_loop_solve(H,h,3,nl,K,phi,lamt,par);
t_total = toc(t_all) - o.t_cert;
tm = [t_eig, o.t_setup + o.t_inner, o.t_outer, t_total];
if ~keepu, o = rmfield(o, {'uref','uhat'}); end
end
function nl = gpe(G)
nl.p = @(v) G*v.^3;  nl.dp = @(v) 3*G*v.^2;  nl.f0 = 0;
end
function c = colnames()
c = {'K','Rphi','R0','nZ','R','lamref','lamhat','etahat','eta1','etaref','newton','steps','inner','ndamped', ...
     'gap0','lfirst','mono','minmass','relres','outer','npolish','fact','match','conv'};
end
function r = rowv(o)
r = [o.K o.Rphi o.R0 o.nZ o.R o.lamref o.lamhat o.etahat o.eta1 o.etaref o.newton o.steps o.inner o.ndamped ...
     o.gap0 o.lfirst o.mono o.minmass o.relres o.outer o.npolish o.fact o.match o.conv];
end
function hdr3()
fprintf('%3s %5s %2s %4s %3s %6s %3s | %12s %10s %10s %10s %3s %3s %4s %3s | %9s %3s %4s %9s | %2s %2s | %8s %8s %8s %8s\n', ...
  'N','Gamma','K','Rphi','R0','nZ','R','lam_ref','eta_hat','eta_1','eta_ref','out','Nwt','inn','pol', ...
  'gap0','lf','mono','minm','mt','cv','setup','inner','refine','total');
end
function prow3(N, G, o, tm)
fprintf('%3d %5g %2d %4d %3d %6d %3d | %12.7f %10.3e %10.3e %10.3e %3d %3d %4d %3d | %9.1e %3s %4d %9.2e | %2d %2d | %8.2f %8.2f %8.2f %8.2f\n', ...
  N, G, o.K, o.Rphi, o.R0, o.nZ, o.R, o.lamref, o.etahat, o.eta1, o.etaref, o.outer, o.newton, o.inner, o.npolish, ...
  o.gap0, ns(o.lfirst), o.mono, o.minmass, o.match, o.conv, tm);
oh = o.ohist;  c = @(nm) find(strcmp(o.ocols, nm));
for j = 1:size(oh,1)
  fprintf('      ohist %2d %4d %6d %3d | %+.6e %+.6e %+9.1e %3s | %8.1e -> %8.1e | %.12f | %d | %+.1e\n', ...
    oh(j,c('k')), oh(j,c('R')), oh(j,c('nZ')), oh(j,c('inner')), oh(j,c('lam0')), oh(j,c('mu')), ...
    oh(j,c('gap0')), ns(oh(j,c('lfirst'))), oh(j,c('etahat')), oh(j,c('eta')), oh(j,c('lam')), oh(j,c('nflip')), oh(j,c('sigma')));
end
fprintf('      stop: %s\n', o.why);
end
function s = ns(x), if isnan(x), s = '--'; else, s = sprintf('%d',x); end, end
function v = getopt(s, f, v)
if isfield(s, f), v = s.(f); end
end

function plot_fig(uref, h, R, N, L, outdir, isoct)
% plot_fig of matlab_v124/run_v124_3d (same layout and fonts); output nodal3d_loop.pdf/png.
x = -L + (1:N)'*h;
U = reshape(uref, [N N N]);
if sum(sum(sum(U(x>0,:,:)))) < 0, U = -U; end
umax = max(abs(U(:)));  iso = 0.32*umax;
Vm = permute(U,[2 1 3]);
fh = figure('Units','inches','Position',[1 1 8 3.6],'Color','w');
fs = 14;   % font size at 8 in width; about 8 pt at 0.40 of the SIAM text width
set(fh,'DefaultAxesFontSize',fs,'DefaultTextFontSize',fs,'DefaultColorbarFontSize',fs-2,'DefaultLegendFontSize',fs-2,'DefaultAxesTitleFontWeight','normal');
if isoct, set(fh,'Visible','off'); end
subplot(1,2,1); hold on
p1 = patch(isosurface(x,x,x,Vm, iso)); isonormals(x,x,x,Vm,p1);
set(p1,'FaceColor',[0.75 0.22 0.17],'EdgeColor','none','FaceAlpha',0.55);
p2 = patch(isosurface(x,x,x,Vm,-iso)); isonormals(x,x,x,Vm,p2);
set(p2,'FaceColor',[0.14 0.44 0.64],'EdgeColor','none','FaceAlpha',0.55);
pn = patch([0 0 0 0],[-3 3 3 -3],[-3 -3 3 3],[0.6 0.6 0.6]);
set(pn,'FaceAlpha',0.15,'EdgeColor','none');
view(-58,18); axis equal; grid on; box on
xlim([-3.1 3.1]); ylim([-3.1 3.1]); zlim([-3.1 3.1]);
xlabel('x'); ylabel('y'); zlabel('z');
camlight headlight; lighting gouraud; material dull
title(sprintf('(a)  R = %d', R));

subplot(1,2,2);
sl = U(:,:,round(N/2));
imagesc(x, x, sl.'); set(gca,'YDir','normal'); axis equal tight; hold on
contour(x, x, sl.', [0 0], 'k', 'LineWidth', 1.4);
colormap(redblue_(256)); caxis([-umax umax]);
cb = colorbar;
if ~isoct, cb.Label.String = 'u_{ref}'; else, ylabel(cb,'u_{ref}'); end
xlim([-4 4]); ylim([-4 4]); xlabel('x'); ylabel('y');
title('(b)');
text( 2.6, 0, '\Omega_1', 'HorizontalAlignment','center');
text(-2.6, 0, '\Omega_2', 'HorizontalAlignment','center');
pdfpath = fullfile(outdir, 'nodal3d_jcp.pdf');  pngpath = fullfile(outdir, 'nodal3d_jcp.png');
drawnow;
if ~isoct && (exist('exportgraphics','file') || exist('exportgraphics','builtin'))
  exportgraphics(fh, pdfpath, 'ContentType', 'vector');  exportgraphics(fh, pngpath, 'Resolution', 300);
else
  print(fh, pngpath, '-dpng', '-r150');
  try, print(fh, pdfpath, '-dpdf'); catch, end
end
close(fh);
fprintf('wrote %s\n', pdfpath);
end
function c = redblue_(m)
b = [0.14 0.44 0.64]; w = [1 1 1]; r = [0.75 0.22 0.17];
h1 = floor(m/2);  t1 = linspace(0,1,h1)'; t2 = linspace(0,1,m-h1)';
c = [b + t1.*(w-b); w + t2.*(r-w)];
end
