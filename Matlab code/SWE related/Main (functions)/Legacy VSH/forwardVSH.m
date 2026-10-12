% Tangential field from VSH coefficients.
% Sums a_lm (electric/TM) and b_lm (magnetic/TE) vector harmonics.
% From VSH repository: https://github.com/tworitdash/VSH_reconstruction 
%
% Inputs:
%   a_lm, b_lm - coefficients, index (l+1, m+Lmax+1)   [(Lmax+1) x (2Lmax+1)]
%   Lmax       - maximum degree
%   TH, PH     - evaluation angles                     [rad, same size]
% Outputs:
%   Etheta, Ephi - tangential field, same size as TH   [same units as a_lm]
% Notes:
%   Radial component is not included (sum c_lm*Y_lm separately).
%   Divides by sin(TH): keep TH away from 0 and pi.
% Requires/ required by: vshFromSWE, sphHarmDeriv

function [Etheta,Ephi] = forwardVSH(a_lm,b_lm,Lmax,TH,PH)
Etheta = zeros(size(TH));
Ephi   = zeros(size(TH));

for l = 1:Lmax
    for m = -l:l

        idx = m + Lmax + 1;

        % Spherical harmonic and derivatives
        [Ylm, dY_dtheta, dY_dphi] = sphHarmDeriv(l,m,TH,PH);

        normFactor = sqrt(l*(l+1));

        % Electric (TM)
        Etheta = Etheta + a_lm(l+1,idx) .* ( dY_dtheta / normFactor );

        Ephi = Ephi + a_lm(l+1,idx) .* ( dY_dphi ./ (sin(TH)*normFactor) );

        % Magnetic (TE)
        Etheta = Etheta - b_lm(l+1,idx) .* ( dY_dphi ./ (sin(TH)*normFactor) );

        Ephi = Ephi + b_lm(l+1,idx) .* ( dY_dtheta / normFactor );
    end
end
end
