% Conjugate spherical harmonic Y_lm* and its derivatives.
% Same as sphHarmDeriv but with exp(-i m phi). Used in projection
% integrals for retrieving VSH coefficients.
% From VSH repository: https://github.com/tworitdash/VSH_reconstruction 
%
% Inputs / Outputs: as sphHarmDeriv.
% Notes:
%   Same pole and phase conventions as sphHarmDeriv.
% Requires/ required by: sphHarmDeriv, dLegendre_dx

function [Ylm,dYdtheta,dYdphi] = sphHarmDerivConj(l,m,theta,phi)
% Normalization
Nm = sqrt((2*l+1)/(4*pi) * factorial(l-abs(m))/factorial(l+abs(m)));

% Associated Legendre
Plm = legendre(l,cos(theta(:)));
Plm = squeeze(Plm(abs(m)+1,:,:));

Plm = reshape(Plm,size(theta));

Ylm = Nm * Plm .* exp(-1i*m*phi);

% d/dphi
dYdphi = -1i*m*Ylm;

% d/dtheta via chain rule
x = cos(theta);
dPlm_dx = dLegendre_dx(l,m,x);
dYdtheta = -sin(theta) .* (Nm * dPlm_dx .* exp(-1i*m*phi));
end