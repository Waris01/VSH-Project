% Regularised least-squares spherical-wave-expansion fit.
% Fits the coefficients of swfModes to scattered field samples (sphere,
% box surface, or any point cloud outside the sources).
%
% Inputs:
%   N          - truncation degree                         [scalar]
%   k          - wavenumber                                [rad/m]
%   r,th,ph    - sample positions                          [m, rad, rad]
%   Er,Et,Ep   - complex field components at the samples   [V/m]
%   c          - radial function type (see swfModes)
%   lambda     - relative Tikhonov weight, 0 = plain LS    [default 1e-6]
% Outputs:
%   Qp   - coefficients, Qp = k*sqrt(eta)*Q                [J x 1], J = 2N(N+2)
%   info - struct: relres (relative residual), cond (cond. of scaled matrix)
% Notes:
%   Columns are scaled to unit norm before solving (h_n grows fast).
%   info.cond calls cond().
% Requires/ required by: swfModes, evalSWE, vshFromSWE

function [Qp, info] = fitSWE(N, k, r, th, ph, Er, Et, Ep, c, lambda)
if nargin < 10, lambda = 1e-6; end

[Fr,Ft,Fp] = swfModes(N,k,r,th,ph,c);
A = [Fr; Ft; Fp];  
b = [Er(:); Et(:); Ep(:)];

sc = 1./max(vecnorm(A,2,1), realmin); % column scaling (h_n grows fast)
As = A.*sc;
J  = size(A,2);

Aaug = [As; lambda*norm(As,2)*eye(J)];
x = Aaug \ [b; zeros(J,1)];
Qp = (x.*sc.').';  Qp = Qp(:);
res = A*Qp - b;

info.relres = norm(res)/norm(b);
info.cond   = cond(As);
end
