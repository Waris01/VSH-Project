% Orthonormal associated Legendre functions and theta-derivatives.
% Hansen's Pbar_n^m(cos th) for m >= 0, WITHOUT Condon-Shortley phase:
%   Pbar_n^m = sqrt((2n+1)/2 * (n-m)!/(n+m)!) * P_n^m
%   int_{-1}^{1} Pbar_n^m Pbar_k^m d(cos th) = delta_nk
%
% Inputs:
%   N  - maximum degree    [scalar]
%   th - polar angle       [rad, K elements]
% Outputs:
%   P  - Pbar_n^m(cos th_k), index P(n+1,m+1,k)    [(N+1) x (N+1) x K]
%   dP - d/dtheta of Pbar_n^m, same indexing       [(N+1) x (N+1) x K]
% Notes:
%   Stable recurrences (no factorials), valid for N of several hundred.
%   Entries with m > n are zero. Negative m is handled by the caller via |m|.
% Requires/ required by: swfModes

function [P, dP] = legendreNorm(N, th)
th = th(:).';  K = numel(th);
c = reshape(cos(th),1,1,K);  s = reshape(sin(th),1,1,K);
P = zeros(N+2, N+2, K); % one spare row/col for m+1 terms
P(1,1,:) = 1/sqrt(2);
for m = 1:N+1
    P(m+1,m+1,:) = sqrt((2*m+1)/(2*m)) .* s .* P(m,m,:);
end
for m = 0:N
    P(m+2,m+1,:) = sqrt(2*m+3) .* c .* P(m+1,m+1,:);
    for n = m+2:N+1
        a = sqrt((4*n^2-1)/(n^2-m^2));
        b = sqrt(((n-1)^2-m^2)/(4*(n-1)^2-1));
        P(n+1,m+1,:) = a .* (c .* P(n,m+1,:) - b .* P(n-1,m+1,:));
    end
end

dP = zeros(N+1, N+1, K);
for n = 1:N
    for m = 0:n
        if m == 0
            lo = -sqrt(n*(n+1)) .* P(n+1,2,:);
        else
            lo =  sqrt((n+m)*(n-m+1)) .* P(n+1,m,:);
        end
        up = sqrt((n-m)*(n+m+1)) .* P(n+1,m+2,:);
        dP(n+1,m+1,:) = 0.5*(lo - up);
    end
end

P = P(1:N+1,1:N+1,:);
end
