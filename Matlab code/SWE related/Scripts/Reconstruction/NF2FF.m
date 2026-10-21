% Near-field -> far-field transform (spherical wave expansion), with planar and CST cross-checks.
%
% Loads a CST Cartesian near-field export, fits the SWE to the outer box surface,
% evaluates the far field analytically (farFieldSWE) and plots patterns and
% directivity. The SWE far field is then compared with a planar plane-wave-spectrum
% transform of the top face and with the CST far-field export.
%
% Data:      file    = one CST near-field export, e.g. 'Nearfield/(15,0).txt'
%            cstFile = matching CST far-field export, e.g. 'Farfield/(15,0).txt' ('' to skip)
% Settings:  f, c, file, origin, N, lambda, rmin, dth, dph, pol, cutPhi, dBmin,
%            cstFile, cmpPhi
% Produces:  5 figures: directivity map (theta-phi), 3D pattern, phi cuts
%            (Ludwig-3 co/cross + total), E_theta/E_phi magnitude maps,
%            SWE vs planar vs CST total |E| cuts;
%            console: fit residual and condition number, peak directivity,
%            asymptotic-FF vs full-SWE check at rchk, planar transform summary,
%            rms dB error vs CST per theta band
% Needs:     loadNearField, fitSWE, evalSWE, farFieldSWE, swfModes, legendreNorm
% Notes:     Points with r < rmin are excluded from the fit (the exterior expansion
%            diverges there). The planar transform is only valid for theta <= 90 deg
%            and is best near broadside. cmpPhi values must be multiples of dph
%            (and of 5 for the CST data). Ludwig-3 co-pol angle 'pol' is measured
%            from the x-axis: 0 = x, 90 = y, 45/135 = slants.
% Related:   NearFieldSWE, ErrorHeatmaps, Nearfieldplots

clear; clc;
f = 15e9;  k = 2*pi*f/299792458;  c = 4;      % e^{+jwt} -> h_n^(2)
file   = 'Nearfield/(40,0).txt';   origin = [5.5 5.5 0.133];   % [mm] centre of min. sphere enclosing antenna
N      = 14;   lambda = 1e-6;   rmin = 15e-3;           % truncation, Tikhonov, min. fit radius [m]
dth = 1; dph = 1;                              % far-field grid step [deg]
pol    = 0;                                    % Ludwig-3 reference pol. angle from x-axis [deg]: 0=x (matches (0,0) data), 90=y, 45/135=slants
cutPhi = [0 45 90 135];                        % [deg] phi cuts
dBmin  = -40;                                  % lower plot limit [dB rel. peak]
cstFile = 'Farfield/(40,0).txt';                      % CST far-field export (Theta,Phi,Abs(E)[dB(V/m)],...); '' to skip
cmpPhi  = [0 90];                              % [deg] phi cuts for the SWE / planar / CST comparison (multiples of 5)

%% Load + select outer-surface points (same logic as Nearfieldplots.m)
[r,th,ph,Er,Et,Ep,xyz_c] = loadNearField(file, origin);   % xyz_c: re-centred [mm]
raw = readmatrix(file,'NumHeaderLines',2);  xyz = raw(:,1:3);
mag = sqrt(abs(Er).^2+abs(Et).^2+abs(Ep).^2);
nz = mag > 0;
xl = [min(xyz(nz,1)) max(xyz(nz,1))];  yl = [min(xyz(nz,2)) max(xyz(nz,2))];
zl = [min(xyz(nz,3)) max(xyz(nz,3))];
onSurf = abs(xyz(:,1)-xl(1))<1e-9 | abs(xyz(:,1)-xl(2))<1e-9 | ...
         abs(xyz(:,2)-yl(1))<1e-9 | abs(xyz(:,2)-yl(2))<1e-9 | ...
         abs(xyz(:,3)-zl(1))<1e-9 | abs(xyz(:,3)-zl(2))<1e-9;
fitset = onSurf & mag > 0 & r >= rmin;

% Fit SWE coefficients
[Q,info] = fitSWE(N,k,r(fitset),th(fitset),ph(fitset),Er(fitset),Et(fitset),Ep(fitset),c,lambda);
fprintf('Fit: %d pts, rel. residual %.3f, cond %.1e\n', nnz(fitset), info.relres, info.cond);

% Far-field evaluation
theta = deg2rad(0:dth:180);  phi = deg2rad(0:dph:360);
[TH,PH] = meshgrid(theta,phi);                 % size [nphi, ntheta]
[Eth,Eph] = farFieldSWE(N,k,Q,TH,PH,c);

% Directivity (numerical integration of radiation intensity)
U    = abs(Eth).^2 + abs(Eph).^2;              % prop. to radiation intensity
Prad = trapz(phi, trapz(theta, U.*sin(TH), 2));
Dir  = 4*pi*U/Prad;                            % linear directivity
fprintf('Peak directivity: %.2f dBi\n', 10*log10(max(Dir(:))));

% Asymptotic FF vs. full SWE evaluation at large radius
rchk = 200;                                    % [m]  (kr >> N^2)
[tt,pp] = meshgrid(linspace(0.2,pi-0.2,9), linspace(0,2*pi,9));
[~,Et2,Ep2] = evalSWE(N,k,rchk*ones(size(tt)),tt,pp,Q,c);
[Eta,Epa]   = farFieldSWE(N,k,Q,tt,pp,c);
ph_fac = exp(-1i*k*rchk)/rchk;                 % c=4 outgoing wave
if c == 3, ph_fac = exp(1i*k*rchk)/rchk; end
fprintf('FF asymptotic vs SWE @ r=%.0f m:  Etheta %.1e  Ephi %.1e (rel. err)\n', rchk, ...
    norm(Et2(:)-Eta(:)*ph_fac)/norm(Et2(:)), norm(Ep2(:)-Epa(:)*ph_fac)/norm(Ep2(:)));


% Planar NF-FF cross-check (plane-wave spectrum on the top face of the box)
%  E_th = j*k/(2*pi) (fx cos(ph) + fy sin(ph)),  E_ph = j*k/(2*pi) cos(th) (-fx sin(ph) + fy cos(ph))
%  fx,fy = sum Ex,Ey * exp(+jk r'.rhat) dA   (e^{+jwt}); valid for theta <= 90 deg, best near broadside.
topset = abs(xyz(:,3)-zl(2))<1e-9 & mag>0;
Pt  = xyz_c(topset,:)*1e-3; % [m], re-centred on the antenna
Ext = raw(topset,4)+1i*raw(topset,5);  Eyt = raw(topset,6)+1i*raw(topset,7);
ux = unique(round(xyz(topset,1),6));  uy = unique(round(xyz(topset,2),6));
dA = median(diff(ux))*median(diff(uy))*1e-6;  % [m^2] grid cell
thP = theta(theta <= pi/2+1e-9);  nP = numel(thP);
Eth_p = nan(size(Eth));  Eph_p = nan(size(Eph));
for ip = 1:numel(phi)
    kx = k*sin(thP(:))*cos(phi(ip));  ky = k*sin(thP(:))*sin(phi(ip));  kz = k*cos(thP(:));
    Ph = exp(1i*(kx*Pt(:,1).' + ky*Pt(:,2).' + kz*Pt(:,3).'));   % [nP x npts]
    fx = Ph*Ext*dA;  fy = Ph*Eyt*dA;
    Eth_p(ip,1:nP) = (1i*k/(2*pi)*(fx*cos(phi(ip)) + fy*sin(phi(ip)))).';
    Eph_p(ip,1:nP) = (1i*k/(2*pi)*cos(thP(:)).*(-fx*sin(phi(ip)) + fy*cos(phi(ip)))).';
end
fprintf('Planar transform: %d points on top face (%d x %d), dA = %.2f mm^2, peak |E| %.2f dB(V/m)\n', ...
    nnz(topset), numel(ux), numel(uy), dA*1e6, 20*log10(max(sqrt(abs(Eth_p(:)).^2+abs(Eph_p(:)).^2))));

%% Plots 
Dd   = 10*log10(max(Dir,eps));  Dmax = max(Dd(:));
% Ludwig-3 co/cross relative to a reference linear polarization at angle 'pol' from x
ExL = Eth.*cos(PH) - Eph.*sin(PH);  % Ludwig-3 x-component
EyL = Eth.*sin(PH) + Eph.*cos(PH);  % Ludwig-3 y-component
a   = deg2rad(pol);
Eco =  cos(a)*ExL + sin(a)*EyL;
Ecx = -sin(a)*ExL + cos(a)*EyL;
nrm = sqrt(max(abs(Eth(:)).^2+abs(Eph(:)).^2));       % peak |E|
dBn = @(E) 20*log10(max(abs(E),eps)/nrm);
thd = rad2deg(theta);  phd = rad2deg(phi);

% 1) Directivity map (theta-phi) and polar-style 3D pattern
figure('Name','Directivity map');
imagesc(phd,thd,Dd.'); axis xy; colormap(jet); cb = colorbar; ylabel(cb,'D [dBi]');
caxis([Dmax+dBmin Dmax]); xlabel('\phi [deg]'); ylabel('\theta [deg]');
title(sprintf('Directivity, peak %.2f dBi @ %.1f GHz',Dmax,f/1e9));

figure('Name','3D pattern');
R = max(Dd - (Dmax+dBmin),0);  R = R/max(R(:));
surf(R.*sin(TH).*cos(PH), R.*sin(TH).*sin(PH), R.*cos(TH), Dd, 'EdgeColor','none');
axis equal; colormap(jet); cb = colorbar; ylabel(cb,'D [dBi]'); caxis([Dmax+dBmin Dmax]);
xlabel x; ylabel y; zlabel z; camlight; lighting gouraud; title('3D far-field pattern');

% 2) Cuts: co/cross (Ludwig-3) and total directivity
figure('Name','Phi cuts','Position',[100 100 1100 700]);
for q = 1:numel(cutPhi)
    [~,ip] = min(abs(phd-cutPhi(q)));
    [~,ip2] = min(abs(phd-mod(cutPhi(q)+180,360)));
    % full cut through the pole: theta -180..180
    ang = [-fliplr(thd(2:end)) thd];
    cut = @(A) [fliplr(A(ip2,2:end)) A(ip,:)];
    subplot(2,2,q);
    plot(ang,cut(dBn(Eco)),'b',ang,cut(dBn(Ecx)),'r--',ang,cut(10*log10(Dir/max(Dir(:)))),'k:','LineWidth',1.3);
    grid on; ylim([dBmin 0]); xlim([-180 180]); xlabel('\theta [deg]'); ylabel('dB rel. peak');
    title(sprintf('\\phi = %d^\\circ / %d^\\circ plane',cutPhi(q),mod(cutPhi(q)+180,360)));
    if q==1, legend(sprintf('co (%g^\\circ pol)',pol),'cross','total','Location','south'); end
end

% 3) E_theta / E_phi magnitude maps
figure('Name','E_theta, E_phi');
subplot(1,2,1); imagesc(phd,thd,dBn(Eth).'); axis xy; title('|E_\theta| [dB]');
subplot(1,2,2); imagesc(phd,thd,dBn(Eph).'); axis xy; title('|E_\phi| [dB]');
for s = 1:2, subplot(1,2,s); colormap(jet); colorbar; caxis([dBmin 0]); xlabel('\phi [deg]'); ylabel('\theta [deg]'); end

% Summary
[~,i] = max(Dd(:));
fprintf('Peak D = %.2f dBi at theta=%.1f deg, phi=%.1f deg\n', Dmax, rad2deg(TH(i)), rad2deg(PH(i)));

% 4) SWE (several N) vs planar vs CST (total |E|, dB(V/m) at 1 m)
Nlist   = [4 6 8 10 12 14 16]; % harmonic truncation orders to test
errFloor = 40; % only score points within this many dB of the CST peak (avoids deep-null dominance)

tot  = @(A,B) 20*log10(max(sqrt(abs(A).^2+abs(B).^2),eps));
Tpl  = tot(Eth_p,Eph_p);
haveCST = ~isempty(cstFile) && exist(cstFile,'file');
if haveCST
    cst = readmatrix(cstFile,'NumHeaderLines',2);   % [theta phi Abs(E) ...]
end
angMax = 180;
ang = -angMax:dth:angMax; % negative angle = opposite half-plane (phi+180)

% Fit + far field for every N 
nN = numel(Nlist);
Tswe_all = cell(1,nN);
for n = 1:nN
    Qn = fitSWE(Nlist(n),k,r(fitset),th(fitset),ph(fitset),Er(fitset),Et(fitset),Ep(fitset),c,lambda);
    [Ethn,Ephn] = farFieldSWE(Nlist(n),k,Qn,TH,PH,c);
    Tswe_all{n} = tot(Ethn,Ephn);
    fprintf('N = %2d done\n', Nlist(n));
end

% Cut indexing (and CST interpolated onto the same angle grid) 
nC = numel(cmpPhi);
lin = cell(1,nC);  cstI = cell(1,nC);
for q = 1:nC
    p0  = cmpPhi(q);
    ph_ = mod(p0 + 180*(ang<0), 360);
    ip  = round(ph_/dph)+1;  it = round(abs(ang)/dth)+1;
    lin{q} = sub2ind(size(Tpl), ip, it);
    if haveCST
        cp = p0; ca = ang;
        if cp > 90, cp = cp-180; ca = -ang; end
        row = cst(:,2)==cp;
        cstI{q} = interp1(cst(row,1), cst(row,3), ca);
    end
end

% Rank N by rms dB error vs CST (all cuts pooled)
rmsN = nan(1,nN);
if haveCST
    cstPk = max(cst(:,3));
    for n = 1:nN
        e = [];
        for q = 1:nC
            d = Tswe_all{n}(lin{q}) - cstI{q};
            d = d(isfinite(d) & cstI{q} > cstPk - errFloor);
            e = [e, d]; %#ok<AGROW>
        end
        rmsN(n) = sqrt(mean(e.^2));
    end
    [~,best] = min(rmsN);
    fprintf('\nrms dB error vs CST (within %d dB of peak, cuts pooled):\n', errFloor);
    for n = 1:nN
        fprintf('  N = %2d : %6.2f dB%s\n', Nlist(n), rmsN(n), repmat(' <-- best',1,n==best));
    end
else
    [~,best] = min(abs(Nlist - N));           
end
others = setdiff(1:nN, best, 'stable');

% Styles for the non-best orders 
styles = {'--','-.',':','--'};
cols   = [0.85 0.33 0.10;      % orange
          0.49 0.18 0.56;      % purple
          0.30 0.75 0.93;      % cyan
          0.50 0.50 0.50];     % grey
alphaV = 0.45;

% Plot 
figure('Name','SWE (multi-N) vs planar vs CST','Position',[100 100 1200 450]);
for q = 1:nC
    p0 = cmpPhi(q);
    subplot(1,nC,q); hold on; grid on;
    leg = {};

    % other N: thin, semi-transparent, varied line styles
    for j = 1:numel(others)
        n = others(j);
        h = plot(ang, Tswe_all{n}(lin{q}), styles{mod(j-1,numel(styles))+1}, 'LineWidth',1.1);
        try, h.Color = [cols(mod(j-1,size(cols,1))+1,:) alphaV]; catch, h.Color = cols(mod(j-1,size(cols,1))+1,:); end
        leg{end+1} = sprintf('SWE N=%d', Nlist(n)); %#ok<AGROW>
    end

    % planar
    plot(ang, Tpl(lin{q}), 'g--', 'LineWidth',1.3);  leg{end+1} = 'planar';

    % CST
    if haveCST
        cp = p0; if cp > 90, cp = cp-180; end
        row = cst(:,2)==cp;
        plot(cst(row,1)*(1-2*(p0>90)), cst(row,3), 'r:', 'LineWidth',1.8);
        leg{end+1} = 'CST';
    end

    % best N on top, solid blue
    plot(ang, Tswe_all{best}(lin{q}), 'b', 'LineWidth',1.8);
    leg{end+1} = sprintf('SWE N=%d (best)', Nlist(best));

    % per-band rms error: best SWE vs planar
    if haveCST
        bands = [0 60; 60 90; 90 180];
        for b = 1:size(bands,1)
            w = abs(ang) > bands(b,1) - (b==1) & abs(ang) <= bands(b,2);
            fprintf('phi=%3d deg, %3d<|theta|<=%3d: rms dB error vs CST  SWE(N=%d) %5.2f   planar %5.2f\n', ...
                p0, bands(b,1), bands(b,2), Nlist(best), ...
                sqrt(mean((Tswe_all{best}(lin{q}(w))-cstI{q}(w)).^2,'omitnan')), ...
                sqrt(mean((Tpl(lin{q}(w))-cstI{q}(w)).^2,'omitnan')));
        end
    end

    Tref = Tswe_all{best};
    xlabel('\theta [deg]'); ylabel('|E| [dB(V/m)]'); xlim([-angMax angMax]); xticks(-180:45:180);
    xline(-90,'k:'); xline(90,'k:');
    ylim([max(Tref(:))-50 max(Tref(:))+3]); legend(leg,'Location','south','FontSize',8);
    title(sprintf('\\phi = %d^\\circ plane',p0));
end