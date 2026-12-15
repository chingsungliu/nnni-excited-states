function run_loop_figs()
% RUN_LOOP_FIGS  Data for the JCP figures of the N-NNI paper.
% Same set-up, solver and parameters as run_loop_1d (tab:1drate K = 2 and
% tab:1dhighK); only adds saving of u_ref and the outer/inner histories.
% Uses the unchanged solver files in the parent folder.
here = fileparts(mfilename('fullpath'));
addpath(fileparts(here));
logf = 'run_loop_figs.txt';
if exist(logf,'file'), delete(logf); end
diary(logf); diary on
fprintf('run_loop_figs start: %s\n', datestr(now));
fprintf('platform: MATLAB %s\n', version);
maxNumCompThreads(1);  fprintf('maxNumCompThreads = %d\n', maxNumCompThreads);
par = struct('tol_inner',1e-12,'maxit',100,'tol',1e-14,'tolS',1e-12, ...
             'maxout',30,'tau',100*eps,'tau_blk',1e-8, ...
             'tol_stall',1e-12,'npolish',3,'W0','robin','cert',true);
wid = {'MATLAB:singularMatrix','MATLAB:nearlySingularMatrix'};
for w = 1:numel(wid), warning('off', wid{w}); end
L = 8;  G = 10;
nl.p = @(v) G*v.^3;  nl.dp = @(v) 3*G*v.^2;  nl.f0 = 0;  nl.mgpe = false;
% ---- tab:1dhighK cases: untrapped GPE, Gamma = 10, N = 262144 ----
N = 262144;  H1 = struct([]);
for K = [10 50 100]
  [H,h] = nnni_build(1,N,L,0);
  j = (1:N)';  phi = sin((K+1)*pi*j/(N+1));
  lamK = (1 - cos((K+1)*pi/(N+1)))/h^2;
  o = nnni_loop_solve(H, h, 1, nl, K, phi, lamK, par);
  fprintf('highK K=%3d R=%3d lam_ref=%.7f eta_hat=%.3e eta_ref=%.3e outer=%d inner=%d\n', ...
          K, o.R, o.lamref, o.etahat, o.etaref, o.outer, o.inner);
  for k = 1:numel(o.ihist)
    fprintf('   inner lam(l), k=%d: %s\n', k-1, sprintf('%.15e ', o.ihist{k}.lam));
  end
  s.K = K; s.N = N; s.h = h; s.x = -L + h*j; s.uref = o.uref; s.lamref = o.lamref;
  s.ihist = o.ihist; s.ohist = o.ohist; s.ocols = o.ocols;
  s.etahat = o.etahat; s.etaref = o.etaref; s.outer = o.outer; s.inner = o.inner; s.R = o.R;
  H1 = [H1 s]; %#ok<AGROW>
end
% ---- tab:1drate case: trapped GPE, K = 2, Gamma = 1, several N ----
nl1.p = @(v) v.^3;  nl1.dp = @(v) 3*v.^2;  nl1.f0 = 0;  nl1.mgpe = false;
R2 = struct([]);  K = 2;
for N = [4096 16384 65536 262144 1048576]
  [H,h] = nnni_build(1,N,L,1);  n = size(H,1);
  rs = RandStream('mt19937ar','Seed',1);  op.v0 = randn(rs,n,1);
  op.v0 = op.v0/norm(op.v0);  op.p = min(n, 2*(K+1)+40);  op.tol = 1e-13;
  [Phi,Dg] = eigs(H, K+1, 0, op);
  [dg,ord] = sort(diag(Dg),'ascend');  Phi = Phi(:,ord);
  o = nnni_loop_solve(H, h, 1, nl1, K, Phi(:,K+1), dg(K+1), par);
  fprintf('rate N=%8d lam_ref=%.7f eta_hat=%.3e eta_1=%.3e eta_ref=%.3e outer=%d\n', ...
          N, o.lamref, o.etahat, o.eta1, o.etaref, o.outer);
  oh = o.ohist;  ce = find(strcmp(o.ocols,'etahat'));  cr = find(strcmp(o.ocols,'eta'));
  for k = 1:size(oh,1), fprintf('   outer k=%d eta_hat=%.3e eta=%.3e\n', k-1, oh(k,ce), oh(k,cr)); end
  s2.N = N; s2.ohist = oh; s2.ocols = o.ocols; s2.ihist = o.ihist; s2.lamref = o.lamref;
  R2 = [R2 s2]; %#ok<AGROW>
end
save('run_loop_figs.mat','H1','R2','-v7');
fprintf('run_loop_figs end: %s\n', datestr(now));
diary off
end
