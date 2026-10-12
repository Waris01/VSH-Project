% Spherical harmonic Y_lm and its angular derivatives.
% Y_lm = N_lm * P_l^|m|(cos theta) * exp(i m phi),
% N_lm = sqrt((2l+1)/(4pi) * (l-|m|)!/(l+|m|)!)
% From VSH repository: https://github.com/tworitdash/VSH_reconstruction 
%
% Inputs:
%   l, m         - degree and order (scalars)
%   theta, phi   - angles                     [rad, same size]
% Outputs:
%   Ylm, dYdtheta, dYdphi - same size as theta
% Notes:
%   Uses MATLAB's legendre (with Condon-Shortley phase, |m| only).
%   Accuracy degrades at the poles; keep theta off 0 and pi.
% Requires/ required by: sphHarmDerivConj, dLegendre_dx, forwardVSH

function [Ylm,dYdtheta,dYdphi] = sphHarmDeriv(l,m,theta,phi)
% Normalization
Nm = sqrt((2*l+1)/(4*pi) * factorial(l-abs(m))/factorial(l+abs(m)));

% Associated Legendre
Plm = legendre(l,cos(theta(:)));
Plm = squeeze(Plm(abs(m)+1,:,:));

Plm = reshape(Plm,size(theta));

Ylm = Nm * Plm .* exp(1i*m*phi);

% d/dphi
dYdphi = 1i*m*Ylm;

% d/dtheta via chain rule
x = cos(theta);
dPlm_dx = dLegendre_dx(l,m,x);
dYdtheta = -sin(theta) .* (Nm * dPlm_dx .* exp(1i*m*phi));
end
