% Full field (incl. radial component) from SWE coefficients.
%
% Inputs:
%   N       - truncation degree used for Qp
%   k       - wavenumber                                  [rad/m]
%   r,th,ph - evaluation points                           [m, rad, rad]
%   Qp      - coefficients from fitSWE                    [J x 1]
%   c       - radial function type (see swfModes)
% Outputs:
%   Er,Et,Ep - complex field components, same size as r   [V/m]
% Notes:
%   Only valid outside the sphere enclosing the sources (h_n diverges inside).
% Requires/ required by: swfModes, fitSWE

function [Er, Et, Ep] = evalSWE(N, k, r, th, ph, Qp, c)
[Fr,Ft,Fp] = swfModes(N,k,r,th,ph,c);

sz = size(r);
Er = reshape(Fr*Qp, sz); 
Et = reshape(Ft*Qp, sz); 
Ep = reshape(Fp*Qp, sz);

end
