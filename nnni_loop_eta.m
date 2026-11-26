function e = nnni_loop_eta(H, nl, u, lam, normH)
% NNNI_LOOP_ETA  Normalized backward error eq:eta of the paper,
%   eta = ||r(u,lam)||_2 / ((sqrt(||H||_1 ||H||_inf) + |lam| + 1) ||u||_2),
% with r from nnni_loop_res (= nnni_eta for pointwise models).
if nargin < 5 || isempty(normH), normH = sqrt(norm(H,1)*norm(H,inf)); end
e = norm(nnni_loop_res(H, nl, u, lam)) / ((normH + abs(lam) + 1)*norm(u));
end
