% Far-field pattern (transverse components) from SWE coefficients.
%
% Inputs:
%   N       - truncation degree used for Qp
%   k       - wavenumber                                  [rad/m]
%   Qp      - coefficients from fitSWE                    [J x 1]
%   th,ph   - observation angles, same-size arrays        [rad, rad]
%   c       - radial function type (3 or 4, outgoing waves only; see swfModes)
% Outputs:
%   Eth,Eph - far-field pattern components, same size as th
%             E_ff = lim r*exp(+/-jkr)*E, so that
%             E(r,th,ph) ~ E_ff * exp(-jkr)/r  for c=4      [V/m * m = V]
% Notes:
%   Uses the large-argument asymptotics of the outgoing radial functions:
%     c=4 (h_n^(2), e^{+jwt}):  z_n ~ j^(n+1) e^{-jkr}/(kr),    (1/x)d(x z_n)/dx ~ -j z_n
%     c=3 (h_n^(1), e^{-iwt}):  z_n ~ (-j)^(n+1) e^{+jkr}/(kr), (1/x)d(x z_n)/dx ~ +j z_n
%   E_r is not returned: it decays as 1/r^2 and vanishes in the far field.
%   Angles th are clamped to [1e-6, pi-1e-6] to stay off the poles.
% Requires/ required by: legendreNorm, fitSWE

function [Eth, Eph] = farFieldSWE(N, k, Qp, th, ph, c)
sz = size(th);  th = th(:);  ph = ph(:);
th = min(max(th,1e-6), pi-1e-6);                 % keep off the poles
[P, dP] = legendreNorm(N, th);
sth = sin(th);
Eth = zeros(numel(th),1);  Eph = Eth;
for n = 1:N
    switch c
        case 4, zf = (1i)^(n+1)/k;   dzf = -1i*zf;
        case 3, zf = (-1i)^(n+1)/k;  dzf =  1i*zf;
        otherwise, error('c must be 3 or 4 (outgoing waves)');
    end
    for m = -n:n
        am  = abs(m);
        Pn  = squeeze(P(n+1,am+1,:));  dPn = squeeze(dP(n+1,am+1,:));
        if m > 0, ph0 = (-1)^m; else, ph0 = 1; end
        pref = ph0/sqrt(2*pi*n*(n+1)) .* exp(1i*m*ph);
        j1 = 2*(n*(n+1)+m-1)+1;  q1 = Qp(j1);  q2 = Qp(j1+1);
        Eth = Eth + pref.*( q1*zf *(1i*m./sth.*Pn) + q2*dzf*dPn );
        Eph = Eph + pref.*(-q1*zf *dPn + q2*dzf*(1i*m./sth.*Pn) );
    end
end
Eth = reshape(Eth,sz);  Eph = reshape(Eph,sz);
end
