% Mode power P(n,m) and mode phase versus scan angle, for four scan planes.
%
% For every scan angle 0..60 deg (step 1 deg) in the planes phi = 0, 90, 180, 270 deg,
% the near-field file is fitted with truncation Nspec to ALL points (same fit as the
% mode spectrum in ErrorHeatmaps). From the complex coefficients Q_smn (s = 1: TE,
% s = 2: TM) the power P(n,m) = |Q_1mn|^2 + |Q_2mn|^2 is computed, normalised to the
% total power of that scan angle, and the TE/TM phases are extracted.
%
% Phase handling (showPhase):
%   - removeConv = true removes the basis-function phase factors, so the plotted phase
%     reflects the field and not the mode normalisation. Pure phase factors, power is
%     unchanged: (-m/|m|)^m of the Hansen convention (m > 0), i^n of h_n^(2), and an
%     extra -i for TM from d(x h_n)/dx.
%   - Each scan angle keeps ONE free global phase. It is fixed by making the strongest
%     coefficient real at the first scan angle of a plane, and afterwards by aligning
%     with the previous scan angle over all modes above trackW (dB re total). This makes
%     the phase continuous versus scan angle; tracking restarts in every plane.
%   - Only phase differences between modes are meaningful, not the absolute phase.
%
% Data:      sprintf(fileFmt, scanAngle, planeAzimuth), e.g. 'Nearfield/(30,0).txt'.
%            The broadside file (0,0) is used for scan angle 0 in every plane.
%            Missing files are skipped, so a coarse test works (angles = 0:15:60).
% Settings:  fileFmt, phis, angles, showAngles, origin, f, c, rmin, useVolume, lambda,
%            Nspec, nPlot, dbLim, mFlip, saveFigs
%            Phase: showPhase, phaseStyle ('domain' coloured cells / 'circles'),
%            dMinPt, cellFrac (circles only), removeConv, trackW, plotTrack
% Produces:  Fig. 1:    gallery of mode triangles (rows: planes, columns: scan angles)
%            Fig. 2:    power per degree n (top) and per order m (bottom) vs scan angle,
%                       white lines = N90 (solid) / N99 (dashed)
%            Fig. 3..:  one figure per scan plane: power triangles (top), TM a_nm and
%                       TE b_nm phase triangles (bottom), columns = showAngles
%            Last fig:  (plotTrack) unwrapped phase of the 4 strongest broadside modes
%                       (TE and TM) versus scan angle, to check the phase tracking
%            If saveFigs: ModeTriangleGallery.png, ModeTriangleEvolution.png,
%                         ModeTriangleCombined_phi<phi>.png (one per plane)
%            Console: N90/N99 at the shown angles
% Needs:     loadNearField, swfModes
% Notes:     Phase colour: hsv, red at +-180 deg, cyan at 0 deg.
% Related:   ErrorHeatmaps
clear; clc; close all;

%% settings
fileFmt    = 'Nearfield/(%d,%d).txt';   % (scan angle, plane azimuth) in degrees
phis       = [0 90 180 270];            % scan planes
angles     = 0:1:60;                    % scan angles [deg]
showAngles = [0 20 40 60];              % columns of the triangle gallery (must be in 'angles')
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
% --- phase figures ---
showPhase  = true;                      % build the combined power + phase figures
phaseStyle = 'domain';                  % 'domain' (coloured cells) or 'circles'
dMinPt     = 1.3;                       % 'circles': minimum diameter [pt]
cellFrac   = 1.15;                      % 'circles': strongest circle diameter / cell width
removeConv = true;                      % remove basis-function phase factors (see header)
trackW     = -40;                       % [dB re total] only modes above this set the global offset
plotTrack  = true;                      % diagnostic: phase versus scan angle of strongest modes

showAngles = intersect(showAngles, angles);
nP = numel(phis);  nA = numel(angles);  nS = numel(showAngles);
mvec = -Nspec:Nspec;  nvec = (1:Nspec).';
tri  = abs(mvec) <= nvec;                         % Nspec x (2Nspec+1) mask of the triangle

% convention compensation factors (Nspec x (2Nspec+1))
[Mg, Ng] = meshgrid(mvec, 1:Nspec);
convM = ones(size(Mg));  convM(Mg > 0) = (-1).^Mg(Mg > 0);   % undo (-m/|m|)^m of Hansen
convTE = (1i).^Ng .* convM;                                   % undo i^n of h_n^(2)
convTM = convTE * (-1i);                                      % undo extra -i of d(xh)/dx
if ~removeConv, convTE = ones(size(convTE));  convTM = convTE; end

%% sweep over the scan angles 
Pnm = nan(Nspec, 2*Nspec+1, nA, nP);              % power per (n,m), each slice sums to 1
Cte = complex(nan(Nspec, 2*Nspec+1, nA, nP));     % complex TE coefficients (s = 1), |C|^2 re total
Ctm = complex(nan(Nspec, 2*Nspec+1, nA, nP));     % complex TM coefficients (s = 2)
G = [];  missing = {};
for iP = 1:nP
    Cprev = [];                                               % phase tracking restarts per plane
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
        P   = zeros(Nspec, 2*Nspec+1);
        CTE = zeros(Nspec, 2*Nspec+1);
        CTM = zeros(Nspec, 2*Nspec+1);
        for n = 1:Nspec
            jj  = (2*n^2-1):(2*n^2+4*n);                      % all (s,m) of degree n
            q   = Qs(jj);
            qte = q(1:2:end);  qtm = q(2:2:end);              % s = 1 (TE), s = 2 (TM), m = -n..n
            if mFlip, qte = flip(qte);  qtm = flip(qtm); end
            idx = Nspec+1+(-n:n);
            CTE(n, idx) = qte.';
            CTM(n, idx) = qtm.';
            P(n, idx)   = (abs(qte).^2 + abs(qtm).^2).';
        end
        tot = sum(P(:));
        Pnm(:,:,iA,iP) = P/tot;

        % remove basis-function phase factors (pure phase, power unchanged)
        CTE = CTE.*convTE;
        CTM = CTM.*convTM;

        % amplitude normalised to total power; remove one global phase offset
        allC = [CTE(:); CTM(:)]/sqrt(tot);
        if isempty(Cprev)
            [~, iMax] = max(abs(allC));
            ph0 = angle(allC(iMax));
        else
            strong = (abs(allC) > 10^(trackW/20)) & (abs(Cprev) > 10^(trackW/20));
            if any(strong)
                ph0 = angle(sum(conj(Cprev(strong)).*allC(strong)));
            else
                ph0 = angle(sum(conj(Cprev).*allC));
            end
        end
        allC  = allC*exp(-1i*ph0);
        Cprev = allC;
        nC = numel(CTE);
        Cte(:,:,iA,iP) = reshape(allC(1:nC),     size(CTE));
        Ctm(:,:,iA,iP) = reshape(allC(nC+1:end), size(CTM));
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
for iP = 1:nP                                          % row 1: degree n
    ax = nexttile(iP);
    imagesc(ax, angles, 1:nPlot, toDb(Pn(1:nPlot,:,iP), dbLim(1)));
    set(ax, 'YDir','normal');  hold(ax,'on');
    plot(ax, angles, N90(:,iP), 'w-',  'LineWidth',1.3);
    plot(ax, angles, N99(:,iP), 'w--', 'LineWidth',1.3);
    caxis(ax, dbLim);  colormap(ax, 'parula');  ylim(ax, [0.5 nPlot+0.5]);
    title(ax, sprintf('\\phi = %d^\\circ', phis(iP)));
    if iP == 1, ylabel(ax, 'degree n'); end
end
for iP = 1:nP                                          % row 2: order m
    ax = nexttile(nP+iP);
    imagesc(ax, angles, mvec, toDb(Pm(:,:,iP), dbLim(1)));
    set(ax, 'YDir','normal');
    caxis(ax, dbLim);  colormap(ax, 'parula');  ylim(ax, [-nPlot nPlot]);
    xlabel(ax, 'scan angle [deg]');
    if iP == 1, ylabel(ax, 'order m'); end
end
cb2 = colorbar(ax);  cb2.Layout.Tile = 'east';  ylabel(cb2, 'power [dB re total]');
title(tl2, 'Power per degree n (top; white: N_{90} solid, N_{99} dashed) and per order m (bottom)');

%%  figures 3: combined power + phase per scan plane 
figsPh = gobjects(0);
if showPhase
    cmapPhase = hsv(360);                          % cyclic: red at +-180 deg, cyan at 0 deg
    for iP = 1:nP
        fg = figure('Name',sprintf('Power + phase triangles, phi = %d deg',phis(iP)), 'Position',[20 40 230*nS+140 820]);
        figsPh(end+1) = fg; %#ok<SAGROW>
        tlO = tiledlayout(fg, 3, 1, 'TileSpacing','compact', 'Padding','compact');

        % top block: power triangles, own colorbar 
        tlTop = tiledlayout(tlO, 1, nS, 'TileSpacing','compact', 'Padding','compact');
        tlTop.Layout.Tile = 1;
        for iS = 1:nS
            ax = nexttile(tlTop);
            iA = find(angles == showAngles(iS));
            T  = toDb(Pnm(1:nPlot,:,iA,iP), dbLim(1));
            T(~tri(1:nPlot,:)) = NaN;
            imagesc(ax, mvec, 1:nPlot, T, 'AlphaData', ~isnan(T));
            set(ax, 'YDir','normal', 'Color',[1 1 1], 'Box','on');
            xlim(ax, [-nPlot-0.5 nPlot+0.5]);  ylim(ax, [0.5 nPlot+0.5]);
            caxis(ax, dbLim);  colormap(ax, 'parula');
            title(ax, sprintf('%d^\\circ', showAngles(iS)));
            if iS == 1, ylabel(ax, {'power', 'degree n'}); end
        end
        cbPow = colorbar(ax);  cbPow.Layout.Tile = 'east';
        ylabel(cbPow, 'power [dB re total]');

        % bottom block: TM (top row) and TE (bottom row) phase, shared phase colorbar 
        tlBot = tiledlayout(tlO, 2, nS, 'TileSpacing','compact', 'Padding','compact');
        tlBot.Layout.Tile = 2;  tlBot.Layout.TileSpan = [2 1];
        for iS = 1:nS
            iA = find(angles == showAngles(iS));
            ax = nexttile(tlBot, iS);                           % TM (a_nm)
            drawPhasor(ax, Ctm(1:nPlot,:,iA,iP), mvec, nPlot, tri, dbLim, phaseStyle, dMinPt, cellFrac);
            if iS == 1, ylabel(ax, {'TM  a_{nm}', 'degree n'}); end
            ax = nexttile(tlBot, nS+iS);                        % TE (b_nm)
            drawPhasor(ax, Cte(1:nPlot,:,iA,iP), mvec, nPlot, tri, dbLim, phaseStyle, dMinPt, cellFrac);
            xlabel(ax, 'order m');
            if iS == 1, ylabel(ax, {'TE  b_{nm}', 'degree n'}); end
        end
        colormap(ax, cmapPhase);  caxis(ax, [-180 180]);
        cbPh = colorbar(ax);  cbPh.Layout.Tile = 'east';
        cbPh.Ticks = -180:90:180;  ylabel(cbPh, 'coefficient phase [deg]');

        if strcmp(phaseStyle, 'circles')
            how = sprintf('hue = phase, circle size = level, modes below %d dB omitted', dbLim(1));
        else
            how = sprintf('hue = phase, fading to grey = level down to %d dB re total', dbLim(1));
        end
        if removeConv, cv = 'basis phase removed'; else, cv = 'raw basis phase'; end
        title(tlO, sprintf('\\phi = %d^\\circ plane: power (top), TM and TE phase (%s; %s; one global phase offset removed)', ...
            phis(iP), how, cv));
    end
end

%% diagnostic: phase of the strongest modes versus scan angle 
if plotTrack
    figT = figure('Name','Phase tracking check','Position',[20 40 330*nP+120 420]);
    tlt = tiledlayout(1, nP, 'TileSpacing','compact', 'Padding','compact');
    for iP = 1:nP
        ax = nexttile;  hold(ax,'on');  grid(ax,'on');
        P0 = Pnm(:,:,1,iP);                                  % pick strongest modes at broadside
        [~, ord] = sort(P0(:), 'descend');
        for q = 1:4
            [n0, im] = ind2sub(size(P0), ord(q));
            for s = 1:2
                if s == 1, CC = Cte; lab = 'TE'; else, CC = Ctm; lab = 'TM'; end
                ph = squeeze(angle(CC(n0, im, :, iP)));
                ph(isnan(ph)) = 0;
                plot(ax, angles, unwrap(ph)*180/pi, 'DisplayName', ...
                    sprintf('%s n=%d m=%d', lab, n0, mvec(im)));
            end
        end
        title(ax, sprintf('\\phi = %d^\\circ', phis(iP)));  xlabel(ax, 'scan angle [deg]');
        if iP == 1, ylabel(ax, 'unwrapped phase [deg]'); end
        if iP == nP, legend(ax, 'Location','eastoutside', 'FontSize',7); end
    end
    title(tlt, 'Phase of the 4 strongest broadside modes (TE and TM) versus scan angle');
end

if saveFigs && exist('exportgraphics','file')==2
    exportgraphics(fig1, 'ModeTriangleGallery.png',   'Resolution',300);
    exportgraphics(fig2, 'ModeTriangleEvolution.png', 'Resolution',300);
    for iP = 1:numel(figsPh)
        exportgraphics(figsPh(iP), sprintf('ModeTriangleCombined_phi%d.png', phis(iP)), 'Resolution',300);
    end
end

%% functions 
function drawPhasor(ax, C, mvec, nPlot, tri, dbLim, style, dMinPt, cellFrac)
    % C: nPlot x (2Nspec+1) complex coefficients, |C|^2 = fraction of the total power
    triP = tri(1:nPlot,:);
    if strcmp(style, 'circles')
        plotCircles(ax, C, mvec, nPlot, triP, dbLim, dMinPt, cellFrac);
    else
        plotDomain(ax, C, mvec, nPlot, triP, dbLim);
    end
    set(ax, 'YDir','normal', 'Box','on', 'Layer','top');
    xlim(ax, [-nPlot-0.5 nPlot+0.5]);  ylim(ax, [0.5 nPlot+0.5]);
end

function plotDomain(ax, C, mvec, nPlot, triP, dbLim)
    % one coloured cell per mode: hue = phase, colour fades to grey as the level drops to dbLim(1)
    A  = triP & isfinite(C);
    C(~isfinite(C)) = 0;
    dB = 20*log10(max(abs(C), realmin));
    v  = min(max((dB - dbLim(1))/(-dbLim(1)), 0), 1);
    H  = hsv2rgb(cat(3, (angle(C)+pi)/(2*pi), ones(size(C)), ones(size(C))));
    RGB = 0.94*(1-v) + H.*v;
    image(ax, mvec, 1:nPlot, RGB, 'AlphaData', double(A));
end

function plotCircles(ax, C, mvec, nPlot, triP, dbLim, dMinPt, cellFrac)
    % one circle per mode: hue = phase, diameter grows linearly with the level in dB
    hold(ax, 'on');
    [M, N] = meshgrid(mvec, 1:nPlot);
    x = M(triP).';  y = N(triP).';                                % grey cells with white gaps
    patch(ax, [x-.5; x+.5; x+.5; x-.5], [y-.5; y-.5; y+.5; y+.5], [0.93 0.94 0.95], ...
        'EdgeColor','w', 'LineWidth',0.5);
    xlim(ax, [-nPlot-0.5 nPlot+0.5]);  ylim(ax, [0.5 nPlot+0.5]);

    cellPt = 10;                                                   % cell width in points
    try
        drawnow;
        fg = ancestor(ax, 'figure');
        cellPt = ax.InnerPosition(3)*fg.Position(3)*72/get(groot,'ScreenPixelsPerInch')/(2*nPlot+1);
    catch
    end
    dMax = cellFrac*cellPt;

    dB   = 20*log10(max(abs(C), realmin));
    keep = triP & isfinite(dB) & dB > dbLim(1);
    if any(keep(:))
        t  = (dB(keep) - dbLim(1))/(-dbLim(1));
        d  = dMinPt + (dMax - dMinPt)*min(max(t,0),1);
        mk = find(keep);
        [d, ord] = sort(d);  mk = mk(ord);                        % weak first, strong on top
        scatter(ax, M(mk), N(mk), d.^2, angle(C(mk))*180/pi, 'filled', 'MarkerEdgeColor','none');
    end
    colormap(ax, hsv(360));  caxis(ax, [-180 180]);
end

function S = loadSelected(file, origin, rmin, useVolume)
    % same data selection as ErrorHeatmaps.m
    [r,th,ph,Er,Et,Ep,xyz_c] = loadNearField(file, origin);   %#ok<ASGLU>
    raw = readmatrix(file,'NumHeaderLines',2);  xyz = raw(:,1:3);
    mag = sqrt(abs(Er).^2+abs(Et).^2+abs(Ep).^2);
    nz  = mag > 0;
    xl = [min(xyz(nz,1)) max(xyz(nz,1))];  yl = [min(xyz(nz,2)) max(xyz(nz,2))];
    zl = [min(xyz(nz,3)) max(xyz(nz,3))];
    onSurf = abs(xyz(:,1)-xl(1))<1e-9 | abs(xyz(:,1)-xl(2))<1e-9 | abs(xyz(:,2)-yl(1))<1e-9 | abs(xyz(:,2)-yl(2))<1e-9 | abs(xyz(:,3)-zl(1))<1e-9 | abs(xyz(:,3)-zl(2))<1e-9;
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
    D(D < floorDb) = floorDb;                  % NaN (missing slices) stays NaN
end
