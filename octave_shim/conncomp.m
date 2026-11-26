function c = conncomp(G)
% Octave stand-in for MATLAB conncomp (test only): components via dmperm
A = G.A; n = size(A,1);
[p,~,r] = dmperm(A);
c = zeros(1,n);
for k = 1:numel(r)-1, c(p(r(k):r(k+1)-1)) = k; end
end
