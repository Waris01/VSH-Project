% Derivative of the associated Legendre function P_l^|m|(x).
% Uses (x^2-1) dP_l^m/dx = l x P_l^m - (l+m) P_{l-1}^m, and the
% sectoral form for m = l.
% From VSH repository: https://github.com/tworitdash/VSH_reconstruction 
%
% Inputs:
%   l, m - degree and order (scalars; |m| is used)
%   x    - argument, x = cos(theta)        [array]
% Outputs:
%   dPdx - derivative, same size as x
% Notes:
%   Includes Matlab's Condon-Shortley phase. Singular at x = +-1 (poles).
% Requires/ required by: sphHarmDeriv, sphHarmDerivConj

function dPdx = dLegendre_dx(l,m,x)
m = abs(m);

P = legendre(l,x);
P_lm = squeeze(P(m+1,:,:));

if m < l
    % Safe recurrence
    P_prev = legendre(l-1,x);
    P_lm1  = squeeze(P_prev(m+1,:,:));

    dPdx = (l*x.*P_lm - (l+m)*P_lm1) ./ (x.^2 - 1);
else
    % m == l (sectoral harmonic)
    dPdx = -l*x .* P_lm ./ (1 - x.^2);
end
end

