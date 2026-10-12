% Hansen power-normalised spherical wave functions F_smn^(c).
% Evaluates all modes of degree 1..N at arbitrary points (r,th,ph).
%
% Inputs:
%   N  - maximum degree                                    [scalar]
%   k  - wavenumber                                        [rad/unit of r]
%   r  - radius                                            [m, same size as th, ph]
%   th - polar angle                                       [rad]
%   ph - azimuth                                           [rad]
%   c  - radial function: 1 = j_n, 3 = h_n^(1) (e^{-iwt}),
%        4 = h_n^(2) (outgoing for e^{+jwt}, e.g. CST)
% Outputs:
%   Fr,Ft,Fp - mode matrices                               [K x J], J = 2N(N+2)
%   jidx     - struct with fields s, n, m (1 x J) for each column
% Conventions:
%   Column j = 2*(n(n+1)+m-1)+s, ordered by degree n, then m = -n..n.
%   s = 1: TE (magnetic) modes, s = 2: TM (electric) modes.
%   The first 2n(n+2) columns are therefore exactly the modes with degree <= n.
%
% Requires/ required by: legendreNorm, fitSWE, evalSWE

function [Fr, Ft, Fp, jidx] = swfModes(N, k, r, th, ph, c)
r = r(:); th = th(:); ph = ph(:); K = numel(r);
th = min(max(th,1e-6), pi-1e-6); % keep off the poles
x = k*r;
J = 2*N*(N+2);
Fr = zeros(K,J); Ft = zeros(K,J); Fp = zeros(K,J);
jidx.s = zeros(1,J); jidx.n = zeros(1,J); jidx.m = zeros(1,J);

% radial functions z_n(x), n = 0..N
Z = zeros(N+1,K);
for n = 0:N
    jn = sqrt(pi./(2*x)).*besselj(n+0.5,x);
    yn = sqrt(pi./(2*x)).*bessely(n+0.5,x);
    switch c
        case 1, Z(n+1,:) = jn.';
        case 3, Z(n+1,:) = (jn + 1i*yn).';
        case 4, Z(n+1,:) = (jn - 1i*yn).';
        otherwise, error('c must be 1, 3 or 4');
    end
end

[P, dP] = legendreNorm(N, th);
sth = sin(th);
for n = 1:N
    z  = Z(n+1,:).';
    dz = Z(n,:).' - n*z./x; % (1/x) d(x z_n)/dx
    for m = -n:n
        am = abs(m);
        Pn  = squeeze(P(n+1,am+1,:));  dPn = squeeze(dP(n+1,am+1,:));
        if m > 0, ph0 = (-1)^m; else, ph0 = 1; end   % (-m/|m|)^m, =1 for m=0
        pref = ph0/sqrt(2*pi*n*(n+1)) .* exp(1i*m*ph);
        for s = 1:2
            j = 2*(n*(n+1)+m-1)+s;
            jidx.s(j)=s; jidx.n(j)=n; jidx.m(j)=m;
            if s == 1
                Ft(:,j) =  pref.*z.*(1i*m./sth.*Pn);
                Fp(:,j) = -pref.*z.*dPn;
            else
                Fr(:,j) =  pref.*(n*(n+1)./x.*z.*Pn);
                Ft(:,j) =  pref.*dz.*dPn;
                Fp(:,j) =  pref.*dz.*(1i*m./sth.*Pn);
            end
        end
    end
end
end
