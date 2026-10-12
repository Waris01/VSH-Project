% Map Hansen SWE coefficients to VSH coefficients on a sphere.
% Gives the VSH coefficients a_lm, b_lm (tangential) plus the radial c_lm
% (E_r = sum c_lm Y_lm), on a sphere of radius r.
%
% Inputs:
%   N  - truncation degree
%   k  - wavenumber                                        [rad/m]
%   r  - sphere radius, outside the enclosing sphere       [m]
%   Qp - coefficients from fitSWE                          [J x 1]
%   c  - radial function type (see swfModes)
% Outputs:
%   a_lm, b_lm, c_lm - indexed (l+1, m+N+1)                [(N+1) x (2N+1)]
% Conventions:
%   Dash's Y_lm uses Matlab's CS-phase Legendre; Hansen's differs by
%   sigma_m = (-1)^m for m < 0 (1 otherwise).
%     a_lm =  sigma_m * (1/kr) d[kr z_n]/d(kr) * Qp_2mn
%     b_lm = -sigma_m * z_n(kr) * Qp_1mn
%     c_lm =  sigma_m * sqrt(n(n+1)) z_n(kr)/(kr) * Qp_2mn
% Requires/ required by: fitSWE, forwardVSH

function [a_lm, b_lm, c_lm] = vshFromSWE(N, k, r, Qp, c)
x = k*r;

a_lm = zeros(N+1,2*N+1); b_lm = a_lm; c_lm = a_lm;
for n = 1:N
    zf = @(q) rad(q,x,c);
    z = zf(n); dz = zf(n-1) - n*z/x;
    for m = -n:n
        sg = 1; if m < 0, sg = (-1)^m; end
        j1 = 2*(n*(n+1)+m-1)+1; j2 = j1+1;
        a_lm(n+1,m+N+1) =  sg*dz*Qp(j2);
        b_lm(n+1,m+N+1) = -sg*z*Qp(j1);
        c_lm(n+1,m+N+1) =  sg*sqrt(n*(n+1))*z/x*Qp(j2);
    end
end
end

function z = rad(n,x,c)
jn = sqrt(pi/(2*x))*besselj(n+0.5,x); yn = sqrt(pi/(2*x))*bessely(n+0.5,x);
switch c, case 1, z = jn; case 3, z = jn+1i*yn; case 4, z = jn-1i*yn; end
end
