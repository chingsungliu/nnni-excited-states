function [H,h] = nnni_build(d,N,L,gamma)
% Build H = A + D(V) for a (possibly anisotropic) harmonic trap on [-L,L]^d.
%   A = -1/2 Laplacian_h  (5-point in 2D, 7-point in 3D), homogeneous
%   Dirichlet, N interior points per dimension, h = 2L/(N+1).
%   V_p = 1/2 sum_k (gamma_k x_{p,k})^2.
%   gamma : length-d vector of trap frequencies (scalar is broadcast).
%           Defaults to all ones (the isotropic trap).  gamma != const
%           breaks the rotational symmetry and lifts the degeneracy of the
%           excited states (restores Assumption LND).
% In 1D, A = (1/(2h^2)) tridiag(-1,2,-1), so A^{-1}=2h^2 T^{-1}.
if nargin < 4 || isempty(gamma), gamma = ones(1,d); end
if isscalar(gamma), gamma = gamma*ones(1,d); end
h = 2*L/(N+1);
e = ones(N,1);
T = spdiags([-e 2*e -e],[-1 0 1],N,N)/(2*h^2);   % -1/2 d^2/dx^2, 1D
I = speye(N);
x = (-L + (1:N)'*h);                               % interior grid, 1D
switch d
  case 1
    A = T;                       V = 0.5*(gamma(1)*x).^2;
  case 2
    A = kron(I,T) + kron(T,I);
    [X,Y] = ndgrid(x,x);
    V = 0.5*((gamma(1)*X(:)).^2 + (gamma(2)*Y(:)).^2);
  case 3
    A = kron(kron(I,I),T) + kron(kron(I,T),I) + kron(kron(T,I),I);
    [X,Y,Z] = ndgrid(x,x,x);
    V = 0.5*((gamma(1)*X(:)).^2 + (gamma(2)*Y(:)).^2 + (gamma(3)*Z(:)).^2);
  otherwise
    error('d must be 1, 2 or 3');
end
H = A + spdiags(V,0,numel(V),numel(V));
end
