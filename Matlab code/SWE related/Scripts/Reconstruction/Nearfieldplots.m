% Ground-truth near field vs. SWE/VSH reconstruction.
%
% For one scan state, fits the SWE to the box surface and plots GT | reconstruction |
% error for Er, Etheta, Ephi and |E| (dB re peak). Then reconstructs the field on a
% sphere of radius rs via the VSH coefficients (a_lm, b_lm, c_lm).
%
% Data:      file = one CST export, e.g. 'Nearfield/(45,270).txt'
% Settings:  file, origin, N, lambda, rmin, rs, dBlim, showExcluded
% Produces:  4 figures (one per quantity, 3 panels each), 1 VSH sphere figure;
%            console: fit residual, relative error per component, VSH-vs-SWE check
% Needs:     loadNearField, fitSWE, evalSWE, swfModes, legendreNorm, vshFromSWE,
%            forwardVSH, sphHarmDeriv, dLegendre_dx
% Notes:     Points with r < rmin are excluded from the fit (the exterior expansion
%            diverges there); showExcluded = true plots them anyway.
% Related:  NearFieldSWE, ErrorHeatmaps

clear; clc; close all;
f = 15e9;  k = 2*pi*f/299792458;   c = 4;          % e^{+j w t}  ->  h_n^(2)
file = 'Nearfield/(0,0).txt';  origin = [5.5 5.5 0.133];  % mm
N = 14;  lambda = 1e-6;  rmin = 15e-3; rs = 0.03;  % [m]
dBlim = [-40 0];
showExcluded = false;   % true: also evaluate/plot points with r<rmin (they diverge)
relerr = @(a,b) norm(a(:)-b(:))/norm(b(:));

%% Load, select outer-surface points, fit
[r,th,ph,Er,Et,Ep,xyz_c] = loadNearField(file, origin);   % xyz_c: re-centred [mm]
raw = readmatrix(file,'NumHeaderLines',2);  xyz = raw(:,1:3);
mag = sqrt(abs(Er).^2+abs(Et).^2+abs(Ep).^2);

nz   = mag > 0;
xl = [min(xyz(nz,1)) max(xyz(nz,1))];
yl = [min(xyz(nz,2)) max(xyz(nz,2))];
zl = [min(xyz(nz,3)) max(xyz(nz,3))];
onSurf = abs(xyz(:,1)-xl(1))<1e-9 | abs(xyz(:,1)-xl(2))<1e-9 | ...
         abs(xyz(:,2)-yl(1))<1e-9 | abs(xyz(:,2)-yl(2))<1e-9 | ...
         abs(xyz(:,3)-zl(1))<1e-9 | abs(xyz(:,3)-zl(2))<1e-9;
valid = onSurf & mag > 0;
fitset = valid & r >= rmin;  
[Q,info] = fitSWE(N,k,r(fitset),th(fitset),ph(fitset), ...
                  Er(fitset),Et(fitset),Ep(fitset),c,lambda);
fprintf('Fit: %d pts, rel. residual %.3f\n', nnz(fitset), info.relres);

% reconstruction at ALL valid surface points (fit + excluded)
plotset = valid;  if ~showExcluded, plotset = fitset; end
[Erf,Etf,Epf] = evalSWE(N,k,r(plotset),th(plotset),ph(plotset),Q,c);
GT   = {Er(plotset), Et(plotset), Ep(plotset)};
FIT  = {Erf, Etf, Epf};
GT{4}  = sqrt(abs(GT{1}).^2 +abs(GT{2}).^2 +abs(GT{3}).^2);
FIT{4} = sqrt(abs(FIT{1}).^2+abs(FIT{2}).^2+abs(FIT{3}).^2);
names = {'E_r','E_\theta','E_\phi','|E|'};
inFit = fitset(plotset);
P = xyz_c(plotset,:);                                  % [mm], centred on the array

%% Error table (fitted points only; inside r<rmin the exterior expansion diverges)
fprintf('\nRelative error (complex) on fitted points, r >= %.0f mm\n', 1e3*rmin);
for q = 1:3
    fprintf('  %-10s  %6.3f\n', names{q}, relerr(FIT{q}(inFit),GT{q}(inFit)));
end
if showExcluded
    for q = 1:3
        fprintf('  %-10s  excluded pts: %.2e (expected: h_n(kr) blows up for r<r0)\n', names{q}, relerr(FIT{q}(~inFit),GT{q}(~inFit)));
    end
end

%% GT | fit | error on the box surface, one figure per quantity
dB = @(a,ref) 20*log10(max(abs(a),eps)./ref);
for q = 1:4
    ref = max(abs(GT{q}));
    figure('Name',['NF ' names{q}]);
    vals = {dB(GT{q},ref), dB(FIT{q},ref), dB(abs(FIT{q})-abs(GT{q}),ref)}; % amplitude error
    if q <= 3, vals{3} = dB(FIT{q}-GT{q},ref); end                          % complex error
    ttl = {['GT ' names{q}], ['SWE/VSH ' names{q}], ['error ' names{q}]};
    for s = 1:3
        subplot(1,3,s);
        scatter3(P(:,1),P(:,2),P(:,3),14,vals{s},'filled');
        axis equal; colormap('jet'); colorbar; caxis(dBlim); view(2);
        xlabel('x [mm]'); ylabel('y [mm]'); zlabel('z [mm]'); title(ttl{s});
    end
    drawnow;
end

%% VSH reconstruction on a sphere of radius rs (a_lm, b_lm, NEW c_lm)
[a_lm,b_lm,c_lm] = vshFromSWE(N,k,rs,Q,c);
theta = linspace(0.02,pi-0.02,60);  phi = linspace(0,2*pi,120);   % stay off the poles (legendre(.) loses accuracy at theta=1e-6)
[TH,PH] = meshgrid(theta,phi);
xs = sin(TH).*cos(PH);  ys = sin(TH).*sin(PH);  zs = cos(TH);

[Et_v,Ep_v] = forwardVSH(a_lm,b_lm,N,TH,PH);         % repo function (tangential)
Er_v = zeros(size(TH));                              % radial part: sum c_lm Y_lm
for l = 1:N
    for m = -l:l
        Ylm  = sphHarmDeriv(l,m,TH,PH);
        Er_v = Er_v + c_lm(l+1,m+N+1).*Ylm;
    end
end
% consistency with the direct SWE evaluation on the same sphere
[Er_s,Et_s,Ep_s] = evalSWE(N,k,rs*ones(size(TH)),TH,PH,Q,c);
fprintf('\nVSH vs SWE on sphere r=%.0f mm:  Er %.1e  Etheta %.1e  Ephi %.1e\n', ...
    1e3*rs, relerr(Er_v,Er_s), relerr(Et_v,Et_s), relerr(Ep_v,Ep_s));

Ev = {Er_v, Et_v, Ep_v, sqrt(abs(Er_v).^2+abs(Et_v).^2+abs(Ep_v).^2)};
figure('Name','VSH reconstruction on sphere');
for q = 1:4
    subplot(1,4,q);
    surface(xs,ys,zs,20*log10(max(abs(Ev{q}),eps)./max(abs(Ev{q}(:)))));
    shading flat; axis equal; colormap('jet'); colorbar; caxis(dBlim); ylim([-1 1]); xlim([-1 1]);
    xlabel('x/r_s'); ylabel('y/r_s'); title(['Ret ' names{q} sprintf(' (r=%.0f mm)',1e3*rs)]);
end