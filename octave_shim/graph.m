function G = graph(I,J,~,n)
% Octave stand-in for MATLAB graph (test only)
G.A = sparse([I(:);J(:)],[J(:);I(:)],1,n,n) + speye(n);
end
