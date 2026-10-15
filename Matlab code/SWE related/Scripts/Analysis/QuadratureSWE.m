% SWE coefficients by quadrature (spherical projection) vs. regularised least squares.
%
% For each scan state, the spherical-wave coefficients are computed in three ways:
% (1) LS (box): regularised least squares on the CST box-surface points (standard method),
% (2) quadrature: Hansen's projection Q_j = <E_t,F_t,j>_S / <F_t,j,F_t,j>_S on a sphere
% r = R, using Gauss-Legendre nodes in cos(theta) and equispaced nodes in phi,
% (3) LS (sphere): least squares on the same sphere samples as the quadrature, which
% separates the effect of the data (single radius, interpolation) from the method.
% The CST export is a Cartesian volume grid, so the field is first interpolated onto the
% sphere. All errors are evaluated at the box-surface points against CST. Quadrature 
% coefficients are independent of N (orthogonality); N only sets how many are used for the 
% reconstruction. One figure per scan state with six panels: |E| from CST, |E| from LS (box) 
% and from quadrature, the two pointwise error maps (dB re peak), and |E| on the sphere R as
% seen by the quadrature.
%
% Data:      scan states [theta phi], files '(t,p).txt' (also in 'nearfield/'),
%            CST volume-grid exports
% Settings:  scan, origin, f, rmin, lambda, Rq (must satisfy r0 < Rq < smallest box
%            half-extent), interpM, Nth/Nph, Nplot, Nsweep, RqSweep, dBlim
% Produces:  one figure per scan state, console tables per scan state (rel. error /
%            median pointwise error of |E| vs N, coefficient differences, sphere
%            diagnostics: discrete orthogonality, |E| holes, radius sweep), final summary
% Needs:     loadNearField, swfModes, legendreNorm (this folder).
% Notes:     Interpolation error and the single-radius sampling limit the quadrature;
%            'linear' interpolation is clearly worse than the spline/cubic/makima options.
%            Local functions: findFile, buildInterp, quadSphere, gaussLeg, fitMulti, errs.
% Related:   near-field VSH / SWE fit scripts (LS on box-surface points)

clear; clc;

%% settings 
scan      = [0 0; 30 0; 60 0];          % [theta phi] of the scan states to reconstruct
origin    = [5.5 5.5 0.133];            % mm, centre of the minimum sphere around the array
f         = 15e9;  k = 2*pi*f/299792458;  c = 4;      % e^{+j w t} -> h_n^(2)
rmin      = 15e-3;                      % [m] box points used for LS and for the error evaluation
lambda    = 1e-6;                       % Tikhonov weight of the least-squares fits
Rq        = 18;                         % [mm] radius of the quadrature sphere (r0 < Rq < box half-extent)
interpM   = 'spline';                   % spline interpolant
Nth       = 64;  Nph = 128;             % Gauss-Legendre nodes in cos(theta), equispaced nodes in phi
Nplot     = 8;                          % truncation used for the plotted reconstructions
Nsweep    = [4 6 8 10 12];              % truncations of the error table
RqSweep   = [16.5 17.5 18 19];          % radii of the sensitivity table (quadrature, N = Nplot)
dBlim     = [-40 0];                    % colour range of |E| [dB re CST peak]
Nsweep    = unique([Nsweep Nplot]);
Nmax      = max(Nsweep);

%% loop over the scan states 
nS = size(scan,1);
Tab = zeros(nS,3,2); % [LS box, quad, LS sphere] x [rel. error, median] at N = Nplot
for is = 1:nS
    file = findFile(scan(is,1),scan(is,2));
    fprintf('\n================ scan state (%g,%g): %s ================\n', scan(is,1), scan(is,2), file);

    % box-surface points 
    [r,th,ph,Er,Et,Ep,xyz_c] = loadNearField(file, origin);
    raw = readmatrix(file,'NumHeaderLines',2);  xyz = raw(:,1:3);
    nz  = sqrt(abs(Er).^2+abs(Et).^2+abs(Ep).^2) > 0;
    xl = [min(xyz(nz,1)) max(xyz(nz,1))];  yl = [min(xyz(nz,2)) max(xyz(nz,2))];  zl = [min(xyz(nz,3)) max(xyz(nz,3))];
    onSurf = abs(xyz(:,1)-xl(1))<1e-9 | abs(xyz(:,1)-xl(2))<1e-9 | abs(xyz(:,2)-yl(1))<1e-9 | ...
             abs(xyz(:,2)-yl(2))<1e-9 | abs(xyz(:,3)-zl(1))<1e-9 | abs(xyz(:,3)-zl(2))<1e-9;
    sel = onSurf & nz & r >= rmin;
    rb = r(sel); thb = th(sel); phb = ph(sel); Pb = xyz_c(sel,:);  K = numel(rb);
    Eg = [Er(sel); Et(sel); Ep(sel)];
    [Fr,Ft,Fp] = swfModes(Nmax,k,rb,thb,phb,c);   Ab = [Fr; Ft; Fp];   clear Fr Ft Fp
    fprintf('%d box points, r = %.1f..%.1f mm\n', K, 1e3*min(rb), 1e3*max(rb));

    % Cartesian volume grid -> interpolants of Ex, Ey, Ez (re-centred coordinates, mm)
    Ecart = [raw(:,4)+1i*raw(:,5), raw(:,6)+1i*raw(:,7), raw(:,8)+1i*raw(:,9)];
    [Ig,ext] = buildInterp(xyz_c, Ecart, interpM);
    fprintf('CST grid half-extents (mm): x [%.1f, %.1f], y [%.1f, %.1f], z [%.1f, %.1f]  ->  Rq must be < %.1f mm\n', ...
            ext(1,1),ext(1,2),ext(2,1),ext(2,2),ext(3,1),ext(3,2), min(abs(ext(:))));

    % quadrature on the sphere Rq
    [Qq,S] = quadSphere(Ig, Rq, Nth, Nph, Nmax, k, c);
    fprintf('Sphere R = %.1f mm (k R = %.2f): max off-diagonal of the discrete orthogonality matrix = %.1e\n', Rq, k*Rq*1e-3, S.orth);
    fprintf('  samples with |E| < 1e-3 of the maximum on the sphere: %.2f %%  (metal / holes if > 0)\n', ...
            100*mean(S.mag < 1e-3*max(S.mag)));

    % error table vs N
    fprintf('\n   N |  LS (box)         quadrature        LS (sphere)      | rel. error / median pointwise error of |E| vs CST\n');
    for N = Nsweep
        J = 2*N*(N+2);
        Qb = fitMulti(Ab(:,1:J), Eg, lambda);
        Qs = fitMulti(S.A(:,1:J), S.Es, lambda);
        [e1,m1] = errs(Ab(:,1:J)*Qb,        Eg, K);
        [e2,m2] = errs(Ab(:,1:J)*Qq(1:J),   Eg, K);
        [e3,m3] = errs(Ab(:,1:J)*Qs,        Eg, K);
        fprintf('  %2d | %.3f / %.3f    %.3f / %.3f    %.3f / %.3f\n', N, e1,m1, e2,m2, e3,m3);
        if N == Nplot
            Tab(is,:,1) = [e1 e2 e3];  Tab(is,:,2) = [m1 m2 m3];
            Qls = Qb;  Qls_sph = Qs;
        end
    end
    J = 2*Nplot*(Nplot+2);
    fprintf('Coefficient difference (N=%d): quadrature vs LS(box) %.3f,  quadrature vs LS(sphere) %.3f\n', Nplot, ...
            norm(Qq(1:J)-Qls)/norm(Qls), norm(Qq(1:J)-Qls_sph)/norm(Qls_sph));

    % sensitivity to the sphere radius
    fprintf('Radius sweep (quadrature, N=%d): ', Nplot);
    for Rv = RqSweep
        try
            Qr = quadSphere(Ig, Rv, Nth, Nph, Nplot, k, c);
            [er,~] = errs(Ab(:,1:J)*Qr(1:J), Eg, K);
            fprintf(' R=%.1f: %.3f ', Rv, er);
        catch
            fprintf(' R=%.1f: outside grid ', Rv);
        end
    end
    fprintf('\n');

    % figure for this scan state
    Ef = {Ab(:,1:J)*Qls, Ab(:,1:J)*Qq(1:J)};
    ttl = {sprintf('LS (box), rel. err. %.3f',Tab(is,1,1)), sprintf('quadrature (R=%g mm), rel. err. %.3f',Rq,Tab(is,2,1))};
    b  = sqrt(abs(Eg(1:K)).^2+abs(Eg(K+1:2*K)).^2+abs(Eg(2*K+1:end)).^2);  pk = max(b);
    figure('Name',sprintf('Quadrature vs LS (%g,%g)',scan(is,1),scan(is,2)),'Position',[20 40 1350 800]);
    subplot(2,3,1);  scatter3(Pb(:,1),Pb(:,2),Pb(:,3),9,20*log10(max(b/pk,1e-6)),'filled');
    axis equal; view(2); caxis(dBlim); colorbar; colormap('jet'); title('|E| CST [dB]'); xlabel('x [mm]'); ylabel('y [mm]');
    for q = 1:2
        a = sqrt(abs(Ef{q}(1:K)).^2+abs(Ef{q}(K+1:2*K)).^2+abs(Ef{q}(2*K+1:end)).^2);
        subplot(2,3,1+q);  scatter3(Pb(:,1),Pb(:,2),Pb(:,3),9,20*log10(max(a/pk,1e-6)),'filled');
        axis equal; view(2); caxis(dBlim); colorbar; title(['|E|, ' ttl{q}]); xlabel('x [mm]'); ylabel('y [mm]');
        subplot(2,3,3+q);  scatter3(Pb(:,1),Pb(:,2),Pb(:,3),9,20*log10(max(abs(a-b)/pk,1e-6)),'filled');
        axis equal; view(2); caxis([-60 0]); colorbar; colormap('jet'); title('| |E_{rec}|-|E_{CST}| | / peak [dB]'); xlabel('x [mm]'); ylabel('y [mm]');
    end
    subplot(2,3,6);  imagesc(rad2deg(S.ph(1,:)),rad2deg(S.th(:,1)), ...
        reshape(20*log10(max(S.mag/max(S.mag),1e-6)),size(S.th)));
    caxis(dBlim); colorbar; colormap('jet'); set(gca,'YDir','normal'); xlabel('\phi [deg]'); ylabel('\theta [deg]');
    title(sprintf('|E| on the sphere R = %g mm (data seen by the quadrature)',Rq));
    if exist('sgtitle','file')
        sgtitle(sprintf('Scan state (\\theta,\\phi) = (%g,%g)^\\circ, N = %d', scan(is,1), scan(is,2), Nplot));
    end
end

%% summary 
fprintf('\n================ summary, N = %d: rel. error / median pointwise error of |E| vs CST ================\n', Nplot);
fprintf('%-12s | %-16s %-16s %-16s\n','scan (th,ph)','LS (box)','quadrature','LS (sphere)');
for is = 1:nS
    fprintf('(%3g,%3g)    | %.3f / %.3f    %.3f / %.3f    %.3f / %.3f\n', scan(is,:), ...
            Tab(is,1,1),Tab(is,1,2), Tab(is,2,1),Tab(is,2,2), Tab(is,3,1),Tab(is,3,2));
end

%% functions 
function file = findFile(t,p)
    cand = {sprintf('(%g,%g)_l.txt',t,p), fullfile('nearfield',sprintf('(%g,%g)_l.txt',t,p)), ...
            fullfile('nearfield',sprintf('(%g,%g).txt',t,p)), sprintf('(%g,%g).txt',t,p)};
    for i = 1:numel(cand)
        if isfile(cand{i}), file = cand{i}; return; end
    end
    error('No near-field file found for (%g,%g); tried: %s', t, p, strjoin(cand,', '));
end

function [Ig,ext] = buildInterp(xyz_c, E, method)
    % regular grid -> 6 interpolants (real/imag of Ex,Ey,Ez); xyz_c in mm, re-centred
    g = cell(1,3);  ix = zeros(size(xyz_c,1),3);
    for d = 1:3
        v = round(xyz_c(:,d),3);  u = unique(v);  [~,ix(:,d)] = ismember(v,u);
        g{d} = linspace(u(1),u(end),numel(u)).';        % exactly uniform axis
    end
    n = [numel(g{1}) numel(g{2}) numel(g{3})];
    if prod(n) ~= size(xyz_c,1), error('The CST export is not a complete regular grid (%d vs %d points)', prod(n), size(xyz_c,1)); end
    lin = sub2ind(n, ix(:,1), ix(:,2), ix(:,3));
    Ig = cell(3,2);
    for c = 1:3
        V = zeros(n);  V(lin) = E(:,c);
        Ig{c,1} = griddedInterpolant(g, real(V), method);
        Ig{c,2} = griddedInterpolant(g, imag(V), method);
    end
    ext = [g{1}(1) g{1}(end); g{2}(1) g{2}(end); g{3}(1) g{3}(end)];
end

function [Q,S] = quadSphere(Ig, R, Nth, Nph, Nmax, k, c)
    % projection coefficients on the sphere of radius R [mm]; also returns the sphere samples
    [xn,wt] = gaussLeg(Nth);   th = acos(xn);   ph = 2*pi*(0:Nph-1)/Nph;
    [TH,PH] = ndgrid(th,ph);   W = wt(:).*ones(1,Nph)*(2*pi/Nph);
    TH = TH(:);  PH = PH(:);  w = W(:);  M = numel(TH);
    X = R*sin(TH).*cos(PH);  Y = R*sin(TH).*sin(PH);  Z = R*cos(TH);
    Ex = Ig{1,1}(X,Y,Z) + 1i*Ig{1,2}(X,Y,Z);
    Ey = Ig{2,1}(X,Y,Z) + 1i*Ig{2,2}(X,Y,Z);
    Ez = Ig{3,1}(X,Y,Z) + 1i*Ig{3,2}(X,Y,Z);
    if any(isnan([Ex;Ey;Ez])), error('Sphere R = %g mm leaves the CST grid', R); end
    Ets = Ex.*cos(TH).*cos(PH) + Ey.*cos(TH).*sin(PH) - Ez.*sin(TH);
    Eps = -Ex.*sin(PH) + Ey.*cos(PH);
    Ers = Ex.*sin(TH).*cos(PH) + Ey.*sin(TH).*sin(PH) + Ez.*cos(TH);
    [Fr,Ft,Fp] = swfModes(Nmax,k,R*1e-3*ones(M,1),TH,PH,c);
    nrm = (abs(Ft).^2 + abs(Fp).^2).' * w; % <F_t,j,F_t,j>
    Q   = ((conj(Ft).*Ets + conj(Fp).*Eps).' * w) ./ nrm; % projections
    G   = Ft'*(w.*Ft) + Fp'*(w.*Fp); % discrete orthogonality check
    d   = sqrt(real(diag(G)));   Gn = G./(d*d.');
    S.orth = max(abs(Gn - eye(size(Gn))),[],'all');
    S.A = [Fr; Ft; Fp];  S.Es = [Ers; Ets; Eps];
    S.mag = sqrt(abs(Ex).^2 + abs(Ey).^2 + abs(Ez).^2);
    S.th = reshape(TH,Nth,Nph);  S.ph = reshape(PH,Nth,Nph);
    S.mag = S.mag(:);
end

function [x,w] = gaussLeg(n)
    % Gauss-Legendre nodes and weights on [-1,1] (Golub-Welsch)
    b = 0.5./sqrt(1-(2*(1:n-1)).^(-2));
    [V,D] = eig(diag(b,1)+diag(b,-1));
    [x,i] = sort(diag(D));  w = 2*(V(1,i).').^2;
end

function Q = fitMulti(A, E, lambda)
    J  = size(A,2);
    sc = 1./max(vecnorm(A,2,1),realmin);
    As = A.*sc;
    x  = [As; lambda*normest(As,1e-2)*eye(J)] \ [E; zeros(J,size(E,2))];
    Q  = x.*sc.';
end

function [e,m] = errs(Ef,Eg,K)
    a = sqrt(abs(Ef(1:K)).^2+abs(Ef(K+1:2*K)).^2+abs(Ef(2*K+1:end)).^2);
    b = sqrt(abs(Eg(1:K)).^2+abs(Eg(K+1:2*K)).^2+abs(Eg(2*K+1:end)).^2);
    e = norm(a-b)/norm(b);   m = median(abs(a-b)./b);
end
