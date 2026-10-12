% Mode power P(n,m) versus scan angle, for four scan planes.
%
% For every scan angle 0..90 deg (step 1 deg) in the planes phi = 0, 90, 180, 270 deg,
% the near-field file is fitted with truncation Nspec to ALL points (same fit as the
% mode spectrum in ErrorHeatmaps) and P(n,m) = |Q_1mn|^2 + |Q_2mn|^2 (TE + TM) is
% computed, normalised to the total power of that scan angle.
%
% Data:      sprintf(fileFmt, scanAngle, planeAzimuth), e.g. 'Nearfield/(30,0).txt'.
%            The broadside file (0,0) is used for scan angle 0 in every plane.
%            Missing files are skipped, so a coarse test works (angles = 0:15:90).
% Settings:  fileFmt, phis, angles, showAngles, Nspec, nPlot, dbLim, mFlip, saveFigs
% Produces:  Fig. 1: gallery of mode triangles (rows: planes, columns: scan angles)
%            Fig. 2: power per degree n (top) and per order m (bottom) vs scan angle,
%                    white lines = N90 (solid) / N99 (dashed)
%            If saveFigs: ModeTriangleGallery.png, ModeTriangleEvolution.png
%            Console: N90/N99 at the shown angles
% Needs:     loadNearField, swfModes, legendreNorm
% Notes:     Set mFlip = true if swfModes ever orders m as +n..-n.
% Related:  ErrorHeatmaps
clear; clc; close all;

%% settings
fileFmt    = 'Nearfield/(%d,%d).txt';   % (scan angle, plane azimuth) in degrees
phis       = [0 90 180 270];            % scan planes
angles     = 0:1:90;                    % scan angles [deg]
showAngles = [0 15 30 45 60 75 90];     % columns of the triangle gallery (must be in 'angles')
origin     = [5.5 5.5 0.133];           % mm, centre of the minimum sphere around the array
f          = 15e9;  k = 2*pi*f/299792458;  c = 4;
rmin       = 15e-3;                     % [m] only points outside the enclosing sphere
useVolume  = false;                     % false: box surface; true: all grid points
lambda     = 1e-6;                      % Tikhonov weight of the fit
Nspec      = 16;                        % truncation of the fit
nPlot      = 10;                        % show degrees n <= nPlot and |m| <= nPlot
dbLim      = [-60 0];                   % colour scale [dB re total power]
mFlip      = false;                     % true if swfModes orders m as +n..-n instead of -n..n
saveFigs   = true;                      % write PNGs next to the script

showAngles = intersect(showAngles, angles);
nP = numel(phis);  nA = numel(angles);  nS = numel(showAngles);
mvec = -Nspec:Nspec;  nvec = (1:Nspec).';
tri  = abs(mvec) <= nvec; % Nspec x (2Nspec+1) mask of the triangle

%% sweep over the scan angles 
Pnm = nan(Nspec, 2*Nspec+1, nA, nP);              % power per (n,m), each slice sums to 1
G = [];  missing = {};
for iP = 1:nP
    for iA = 1:nA
        ang = angles(iA);
        phiF = phis(iP);  if ang == 0, phiF = 0; end          % broadside is one file
        file = sprintf(fileFmt, ang, phiF);
        if ~isfile(file), missing{end+1} = file; continue; end %#ok<SAGROW>
        S = loadSelected(file, origin, rmin, useVolume);
        if isempty(G) || ~sameGeometry(S, G.S)                % rebuild mode matrix only if needed
            G = buildFit(S, Nspec, k, c, lambda);
        end
        x  = G.R \ (G.Q1' * S.Egt);
        Qs = x .* G.sc.';
        P  = zeros(Nspec, 2*Nspec+1);
        for n = 1:Nspec
            jj  = (2*n^2-1):(2*n^2+4*n);                      % all (s,m) of degree n
            pw  = abs(Qs(jj)).^2;
            pm2 = pw(1:2:end) + pw(2:2:end);                  % TE + TM for m = -n..n
            if mFlip, pm2 = flip(pm2); end
            P(n, Nspec+1+(-n:n)) = pm2.';
        end
        Pnm(:,:,iA,iP) = P/sum(P(:));
    end
    fprintf('plane phi = %3d deg done\n', phis(iP));
end
if numel(missing) == nA*nP, error('No near-field file found (fileFmt = %s)', fileFmt); end
if ~isempty(missing)
    fprintf('%d files not found (skipped), e.g. %s\n', numel(missing), missing{1});
end

%% derived quantities 
Pn   = reshape(sum(Pnm,2), Nspec, nA, nP);        % power per degree n
Pm   = reshape(sum(Pnm,1), 2*Nspec+1, nA, nP);    % power per order m
cumP = cumsum(Pn,1);
N90  = nan(nA,nP);  N99 = nan(nA,nP);
for iP = 1:nP
    for iA = 1:nA
        cc = cumP(:,iA,iP);
        if ~any(isnan(cc)), N90(iA,iP) = find(cc>=0.90,1);  N99(iA,iP) = find(cc>=0.99,1); end
    end
end
fprintf('\nN90 / N99 at the shown scan angles:\n');
for iP = 1:nP
    fprintf('  phi = %3d deg:', phis(iP));
    for iS = 1:nS
        iA = find(angles == showAngles(iS));
        fprintf('  %d deg: %g/%g', showAngles(iS), N90(iA,iP), N99(iA,iP));
    end
    fprintf('\n');
end

%% figure 1: triangle gallery 
fig1 = figure('Name','Mode triangle vs scan angle','Position',[20 40 210*nS+120 190*nP+90]);
tl = tiledlayout(nP, nS, 'TileSpacing','compact', 'Padding','compact');
for iP = 1:nP
    for iS = 1:nS
        ax = nexttile;
        iA = find(angles == showAngles(iS));
        T  = toDb(Pnm(1:nPlot,:,iA,iP), dbLim(1));
        T(~tri(1:nPlot,:)) = NaN;
        imagesc(ax, mvec, 1:nPlot, T, 'AlphaData', ~isnan(T));
        set(ax, 'YDir','normal', 'Color',[1 1 1]);
        xlim(ax, [-nPlot nPlot]);  ylim(ax, [0.5 nPlot+0.5]);
        caxis(ax, dbLim);  colormap(ax, 'parula');
        if iP == 1,  title(ax, sprintf('%d^\\circ', showAngles(iS))); end
        if iS == 1,  ylabel(ax, {sprintf('\\phi = %d^\\circ', phis(iP)), 'degree n'}); end
        if iP == nP, xlabel(ax, 'order m'); end
    end
end
cb = colorbar(ax);  cb.Layout.Tile = 'east';  ylabel(cb, 'power [dB re total]');
title(tl, 'Mode triangle P(n,m) = |Q_{TE}|^2 + |Q_{TM}|^2 versus scan angle');

%% figure 2: evolution over all scan angles  
fig2 = figure('Name','Mode power vs scan angle','Position',[20 40 330*nP+120 640]);
tl2 = tiledlayout(2, nP, 'TileSpacing','compact', 'Padding','compact');
for iP = 1:nP % row 1: degree n
    ax = nexttile(iP);
    imagesc(ax, angles, 1:nPlot, toDb(Pn(1:nPlot,:,iP), dbLim(1)));
    set(ax, 'YDir','normal');  hold(ax,'on');
    plot(ax, angles, N90(:,iP), 'w-',  'LineWidth',1.3);
    plot(ax, angles, N99(:,iP), 'w--', 'LineWidth',1.3);
    caxis(ax, dbLim);  colormap(ax, 'parula');  ylim(ax, [0.5 nPlot+0.5]);
    title(ax, sprintf('\\phi = %d^\\circ', phis(iP)));
    if iP == 1, ylabel(ax, 'degree n'); end
end
for iP = 1:nP % row 2: order m
    ax = nexttile(nP+iP);
    imagesc(ax, angles, mvec, toDb(Pm(:,:,iP), dbLim(1)));
    set(ax, 'YDir','normal');
    caxis(ax, dbLim);  colormap(ax, 'parula');  ylim(ax, [-nPlot nPlot]);
    xlabel(ax, 'scan angle [deg]');
    if iP == 1, ylabel(ax, 'order m'); end
end
cb2 = colorbar(ax);  cb2.Layout.Tile = 'east';  ylabel(cb2, 'power [dB re total]');
title(tl2, 'Power per degree n (top; white: N_{90} solid, N_{99} dashed) and per order m (bottom)');

if saveFigs && exist('exportgraphics','file')==2
    exportgraphics(fig1, 'ModeTriangleGallery.png',   'Resolution',300);
    exportgraphics(fig2, 'ModeTriangleEvolution.png', 'Resolution',300);
end

%% functions 
function S = loadSelected(file, origin, rmin, useVolume)
    % same data selection as ErrorHeatmaps.m
    [r,th,ph,Er,Et,Ep,xyz_c] = loadNearField(file, origin);   %#ok<ASGLU>
    raw = readmatrix(file,'NumHeaderLines',2);  xyz = raw(:,1:3);
    mag = sqrt(abs(Er).^2+abs(Et).^2+abs(Ep).^2);
    nz  = mag > 0;
    xl = [min(xyz(nz,1)) max(xyz(nz,1))];  yl = [min(xyz(nz,2)) max(xyz(nz,2))];
    zl = [min(xyz(nz,3)) max(xyz(nz,3))];
    onSurf = abs(xyz(:,1)-xl(1))<1e-9 | abs(xyz(:,1)-xl(2))<1e-9 | ...
             abs(xyz(:,2)-yl(1))<1e-9 | abs(xyz(:,2)-yl(2))<1e-9 | ...
             abs(xyz(:,3)-zl(1))<1e-9 | abs(xyz(:,3)-zl(2))<1e-9;
    if useVolume, valid = nz; else, valid = onSurf & nz; end
    sel = valid & r >= rmin;
    S.r = r(sel);  S.th = th(sel);  S.ph = ph(sel);
    S.Egt = [Er(sel); Et(sel); Ep(sel)];
end

function tf = sameGeometry(S, T)
    tf = numel(S.r)==numel(T.r) && max(abs(S.r-T.r))<1e-12 && max(abs(S.th-T.th))<1e-9 && max(abs(S.ph-T.ph))<1e-9;
end

function G = buildFit(S, Nspec, k, c, lambda)
    % mode matrix + economy QR of the regularised system, reused for every file
    [Fr,Ft,Fp] = swfModes(Nspec,k,S.r,S.th,S.ph,c);
    A  = [Fr; Ft; Fp];  clear Fr Ft Fp
    J  = size(A,2);
    sc = 1./max(vecnorm(A,2,1),realmin);
    As = A.*sc;
    [Q,R] = qr([As; lambda*normest(As,1e-2)*eye(J)], 0);
    G.Q1 = Q(1:size(A,1),:);  G.R = R;  G.sc = sc;  G.S = S;
end

function D = toDb(P, floorDb)
    D = 10*log10(P);
    D(D < floorDb) = floorDb; % NaN (missing slices) stays NaN
end