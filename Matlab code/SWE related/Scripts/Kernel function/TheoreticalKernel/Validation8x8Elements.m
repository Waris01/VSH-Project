% Element model vs. measured 8x8 array: per-element near field on the scan plane.
%
% Fits element-centred SWEs (order Nel) to the 16 single-element near fields of the
% 4x4 library, as in the 16x16 kernel script. Each measured element (E<nn>_001_<pol>.mat,
% Nm x Nm array, planar scan at zProbe) is assigned library patch(es) by its class
% (corner | edge | centre, see interiorMode). The embedded model (class-specific patch)
% and the identical-element model (average of the four inner patches) are evaluated on
% the scan plane, with the library scaled to the measured pitch (s = dMeas/d, compared
% at the equivalent frequency fEq = f/s). For each element, the best complex scale a
% gives the relative error ||m - a*c||/||m|| of both models, per field component
% (x | y | auto). A back-projection of the scan (angular spectrum) estimates the
% measured element position, and the error floor and the paired class effect
% eI^2 - eE^2 (embedding helps when > 0) separate the class-dependent part from the
% common error.
%
% Data:      folder4     = 4x4 single-element exports, e.g. 'Broadside 4by4/NF_p12.txt'
%            measFolder  = scan files, e.g. '8x8 measurements/E01_001_V.mat'
%                          (positions [mm], frequencies [Hz], CpxData = Re, Im)
% Settings:  library: f, d, folder4, firstIsX, org4, rmin4, Nel, pFit, lamB,
%            interiorMode, afRefFiles
%            measurement: measFolder, filePat, polList, Nm, elemList, dMeas, xCentre,
%            yCentre, zProbe, zShift, applyShift, elShiftMeas, fUse, conjMeas, compUse,
%            maskDB, zList, doHolo, plotElems
% Produces:  per selected element: 1 figure of near-field maps (measured | embedded |
%            identical | phase difference), 1 figure of amplitude/phase cuts through the
%            element position, 1 sensitivity map (error vs frequency and zShift);
%            summary figures: error per element/polarisation and vs frequency, paired
%            class effect with the common floor removed;
%            console: library fit residual, scale s and fEq, back-projected vs nominal
%            element position, per-element table (error, correlation, dB/phase
%            deviation, level vs first element), mean error per class, error floor,
%            paired class effect
% Needs:     loadLib, surfaceSel, patchName, mapIdx, nDegVec, elementOp, elementOpXYZ,
%            fitW, relL2c, libLabel, loadMeas, toGrid, evalEl, fitErr, holoCentre,
%            swfModes
% Notes:     The library functions are copied unchanged from the 16x16 kernel script.
%            The measured array is a scaled version of the library, so the comparison is
%            only valid near fEq; if fEq lies outside the sweep, the nearest sweep
%            frequency is used with a warning. elShiftMeas (measured minus nominal
%            element position) comes from the back-projection of this data set, and
%            applyShift = false sets it to zero. conjMeas = false is correct for
%            e^{+j w t} data (checked on E01). The error floor is taken from the centre
%            elements, where both models coincide by construction; the paired metric
%            eI^2 - eE^2 cancels it, and the centre std is its noise level. Statistics
%            are restricted to points above -maskDB re the measured peak. Elements are
%            compared per polarisation, assuming equal channel gains.
% Related:   TheoryKernel16x16, KernelTheory, NearFieldSWE

clear; clc; close all;

%% SETTINGS - library 
f  = 15e9;  c0 = 299792458;  k = 2*pi*f/c0;  c = 4;      % e^{+j w t} -> h_n^(2)
d  = 11e-3;  dmm = 1e3*d;                                % library pitch
folder4  = 'Broadside 4by4';
firstIsX = true;                % file NF_p<a><b>: a = x index, b = y index
org4     = [1.5*dmm 1.5*dmm 0.133];   % mm, box centre of the library files
rmin4    = 0;                   % [m]
Nel      = 6;  pFit = 4;  lamB = 1e-3;
interiorMode = 'half';          % 'half' | 'single' | 'avg' 
afRefFiles = [1 1; 1 2; 2 1; 2 2]; % inner patches averaged for the identical-element model
afRef = afRefFiles(:,1)*4 + afRefFiles(:,2) + 1;

%% SETTINGS - measurement
measFolder = '8x8 measurements';
filePat    = 'E%02d_001_%s.mat';   % element number, polarisation  (E01_001_V.mat)
polList    = {'V','H'};
Nm         = 8;                 % measured array is Nm x Nm
elemList   = 1:64;              % elements to look for; missing files are skipped
dMeas      = 5.77;              % [mm] measured element pitch (lambda/2 at 26 GHz; check against your design data)
xCentre    = [];                % [mm] array centre in the scan frame; [] -> middle of the scanned range
yCentre    = [];                %      (scan stage y runs 241..311 -> centre 276)
zProbe     = 47;                % [mm] probe - array aperture
zShift     = 0;                 % [mm] aperture above the patch plane (see note 2); positive = larger distance
applyShift = true;              % true: use elShiftMeas below; false: all offsets zero 
elShiftMeas = struct('V',[0 0.8],'H',[-1.0 0.8]);   % [mm] measured minus nominal element position (x y), mean of the
                                %   differences printed by the back-projection for this data set
if applyShift, elShift = elShiftMeas; else, elShift = struct('V',[0 0],'H',[0 0]); end
fUse       = [];                % [Hz] measurement frequency; [] -> sweep frequency closest to fEq = f/s
conjMeas   = false;             % true if the measurement uses e^{-j w t} (checked on E01: false is correct)
compUse    = 'auto';            % model component compared with the measurement: 'x' | 'y' | 'auto'
maskDB     = 25;                % dB statistics only where |E_meas| > -maskDB dB re its peak
zList      = -6:2:20;           % [mm] zShift values of the sensitivity map
doHolo     = true;              % back-project the scan and print the measured element position vs nominal
plotElems  = [];                % [] -> first element found of each class; or e.g. [1 2 28]

%% LOAD LIBRARY (all 16 files) AND FIT THE ELEMENT SWE (identical to the 16x16 script)
nF = 16;  EL = [];  lib = [];  pat = zeros(nF,2);
for f1 = 1:nF
    a = floor((f1-1)/4);  b = mod(f1-1,4);
    fn = fullfile(folder4,patchName([a b],firstIsX));
    if ~isfile(fn), error('Library file missing: %s',fn); end
    Lc = loadLib(fn,org4,rmin4);
    if f1 == 1
        lib = Lc;  EL = zeros(numel(Lc.E),nF);
    else
        if Lc.K ~= lib.K || norm(Lc.P-lib.P,'fro') > 1e-6, error('%s: different grid than the first file',fn); end
    end
    EL(:,f1) = Lc.E;
    pat(f1,:) = [a b]*dmm - org4(1:2); % patch position rel. to box centre [mm] = element-SWE centre
end
Jel = 2*Nel*(Nel+2);
wj  = nDegVec(Nel).^pFit;
Q = zeros(Jel,nF);  resFull = zeros(1,nF);
for f1 = 1:nF
    A4 = elementOp(Nel,k,c,lib.P,lib.th,lib.ph,pat(f1,:));
    Q(:,f1) = fitW(A4,EL(:,f1),lamB,wj);
    resFull(f1) = relL2c(A4*Q(:,f1),EL(:,f1));
end
Qid = mean(Q(:,afRef),2);                              % identical element: average of the four inner patches
fprintf('Library: %d box points, element SWE Nel = %d, pFit = %g, lamB = %.0e, fit residual mean %.3f max %.3f\n', lib.K,Nel,pFit,lamB,mean(resFull),max(resFull));

%% MEASUREMENT FILES THAT EXIST
cand = {};  candEl = [];  candPol = {};
for n = elemList
    for ip = 1:numel(polList)
        fn = fullfile(measFolder,sprintf(filePat,n,polList{ip}));
        if isfile(fn)
            cand{end+1} = fn;  candEl(end+1) = n;  candPol{end+1} = polList{ip}; %#ok<SAGROW>
        end
    end
end
if isempty(cand), error('No measurement files found in %s (pattern %s)',measFolder,filePat); end
S0 = load(cand{1},'frequencies');  fv = S0.frequencies(:);

s   = dMeas/dmm;                                       % scale: measured array = library x s
fEq = f/s;                                             % frequency at which the scaled library has the same electrical size
if isempty(fUse), fMeas = min(max(fEq,fv(1)),fv(end)); else, fMeas = fUse; end
[~,iF] = min(abs(fv-fMeas));
fprintf('Scale s = %.4f (measured pitch %.2f mm vs library %.1f mm); equivalent frequency fEq = %.2f GHz; sweep %.2f-%.2f GHz\n', s,dMeas,dmm,fEq/1e9,fv(1)/1e9,fv(end)/1e9);
if fEq < fv(1) || fEq > fv(end)
    warning('fEq = %.2f GHz is outside the measured sweep; using %.2f GHz (pitch in wavelengths: library %.3f, measured %.3f)', fEq/1e9,fv(iF)/1e9,d*f/c0,dMeas*1e-3*fv(iF)/c0);
end
fprintf('Using f = %.3f GHz, zProbe = %g mm + zShift = %g mm, compUse = %s, applyShift = %d\n', fv(iF)/1e9,zProbe,zShift,compUse,applyShift);
fprintf('%d measurement files found.\n\n',numel(cand));

%% COMPARE EVERY MEASURED ELEMENT WITH THE MODEL
clsName = {'corner','edge','center'};
R = [];
for ic = 1:numel(cand)
    n = candEl(ic);  pol = candPol{ic};
    ix = floor((n-1)/Nm);  iy = mod(n-1,Nm);
    cls = 3 - ((ix==0 || ix==Nm-1) + (iy==0 || iy==Nm-1));     % 1 corner, 2 edge, 3 centre
    la = mapIdx(ix,Nm,interiorMode);  lb = mapIdx(iy,Nm,interiorMode);
    [LA,LB] = ndgrid(la,lb);
    files = (LA(:)*4 + LB(:) + 1).';                           % library file(s) representing this element
    Qemb  = mean(Q(:,files),2);

    M = loadMeas(cand{ic},conjMeas);
    if isempty(xCentre), xC = mean([min(M.pos(:,1)) max(M.pos(:,1))]); else, xC = xCentre; end
    if isempty(yCentre), yC = mean([min(M.pos(:,2)) max(M.pos(:,2))]); else, yC = yCentre; end
    xr = M.pos(:,1)-xC;  yr = M.pos(:,2)-yC;                   % scan points rel. to the array centre [mm]
    xel = (ix-(Nm-1)/2)*dMeas + elShift.(pol)(1);              % element position [mm]: nominal grid + elShift
    yel = (iy-(Nm-1)/2)*dMeas + elShift.(pol)(2);
    [~,~,jx] = unique(round(M.pos(:,1)*1e3));  [~,~,jy] = unique(round(M.pos(:,2)*1e3));
    nx = max(jx);  ny = max(jy);
    xs = accumarray(jx,xr,[],@mean).';  ys = accumarray(jy,yr,[],@mean);  % grid axes (row / column vectors)

    m   = M.Z(:,iF);                                           % measured complex field on the plane
    rm  = [xr-xel, yr-yel, (zProbe+zShift)*ones(size(xr))]/s;  % points rel. to the element, library scale [mm]
    [ExE,EyE] = evalEl(Nel,k,c,Qemb,rm);
    [ExI,EyI] = evalEl(Nel,k,c,Qid, rm);

    eX = fitErr(m,ExE);  eY = fitErr(m,EyE);
    switch lower(compUse)
        case 'x',    cmp = 1;
        case 'y',    cmp = 2;
        otherwise,   cmp = 1 + (eY < eX);
    end
    if cmp == 1, cE = ExE; cI = ExI; else, cE = EyE; cI = EyI; end
    cmpName = 'xy';  cmpName = cmpName(cmp);

    [eE,aE,rhoE] = fitErr(m,cE);   [eI,aI,rhoI] = fitErr(m,cI);
    msk = abs(m) >= max(abs(m))*10^(-maskDB/20);
    dBE = 20*log10(abs(aE*cE)./abs(m));   dBI = 20*log10(abs(aI*cI)./abs(m));
    phE = angle(m./(aE*cE))*180/pi;       phI = angle(m./(aI*cI))*180/pi;

    Zall = M.Z;   % error versus measurement frequency
    epsFE = vecnorm(Zall - cE*((cE'*Zall)/(cE'*cE)),2,1)./vecnorm(Zall,2,1);
    epsFI = vecnorm(Zall - cI*((cI'*Zall)/(cI'*cI)),2,1)./vecnorm(Zall,2,1);

    r.el = n;  r.cls = cls;  r.pol = pol;  r.files = files;  r.cmp = cmpName;  r.ix = ix;  r.iy = iy;
    r.eE = eE;  r.eI = eI;  r.rhoE = rhoE;  r.rhoI = rhoI;  r.eX = eX;  r.eY = eY;
    r.aE = aE;  r.aI = aI;
    r.dbE = median(abs(dBE(msk)));  r.dbI = median(abs(dBI(msk)));
    r.phE = median(abs(phE(msk)));  r.phI = median(abs(phI(msk)));
    r.xel = xel;  r.yel = yel;  r.xs = xs;  r.ys = ys;  r.msk = msk;  r.epsFE = epsFE;  r.epsFI = epsFI;
    r.Gm = toGrid(m,jx,jy,ny,nx);  r.GE = toGrid(aE*cE,jx,jy,ny,nx);  r.GI = toGrid(aI*cI,jx,jy,ny,nx);
    r.Qemb = Qemb;  r.Z = Zall;  r.rmBase = [xr-xel, yr-yel];  r.jx = jx;  r.jy = jy;  r.nx = nx;  r.ny = ny;
    R = [R r]; %#ok<AGROW>

    if doHolo
        [xp,yp] = holoCentre(xs,ys,r.Gm,fv(iF),zProbe+zShift);
        fprintf('E%02d %s: back-projected centre (%.1f, %.1f) mm, nominal+shift (%.1f, %.1f) mm, difference (%.1f, %.1f) mm\n', n,pol,xp,yp,xel,yel,xp-xel,yp-yel);
    end
end
fvGHz = fv/1e9;

%% TABLE
[~,ord] = sortrows([[R.cls].', [R.el].']);   R = R(ord);
polsInR = unique({R.pol},'stable');
aRef = struct(); % reference scale per polarisation (first element)
for ip = 1:numel(polsInR)
    i1 = find(strcmp({R.pol},polsInR{ip}),1);
    aRef.(polsInR{ip}) = [abs(R(i1).aE) abs(R(i1).aI)];
end
fprintf('\n   el  class   pol cmp  lib | rel.err emb  ident | corr emb | median|dB| emb ident | median|ph| emb ident | level vs 1st [dB] emb ident | err x / y\n');
for i = 1:numel(R)
    ar = aRef.(R(i).pol);
    R(i).lvE = 20*log10(abs(R(i).aE)/ar(1));   R(i).lvI = 20*log10(abs(R(i).aI)/ar(2));
    fprintf('  %3d  %-6s  %s   %s   %-5s| %6.3f %6.3f | %6.3f   | %6.2f %6.2f      | %6.1f %6.1f        | %+6.2f %+6.2f           | %.2f / %.2f\n', ...
            R(i).el,clsName{R(i).cls},R(i).pol,R(i).cmp,libLabel(R(i).files), R(i).eE,R(i).eI,R(i).rhoE,R(i).dbE,R(i).dbI,R(i).phE,R(i).phI,R(i).lvE,R(i).lvI,R(i).eX,R(i).eY);
end
fprintf('\nMean relative error per class (embedded / identical):\n');
for cl = 1:3
    ii = [R.cls] == cl;
    if any(ii), fprintf('  %-6s (%2d files): %.3f / %.3f\n',clsName{cl},nnz(ii),mean([R(ii).eE]),mean([R(ii).eI])); end
end
fprintf(['rel.err = ||m - a*c|| / ||m|| after the best complex scale a;  level vs 1st = |a| relative to the first element of the\n' ...
         'same polarisation (constant if the model predicts the relative element levels, assuming equal channel gains).\n']);

%% ERROR FLOOR AND PAIRED CLASS EFFECT
% Floor: rms error of the centre elements per polarisation. For these the embedded and the identical model
% are (nearly) the same field, so their error is the common part (polarisation mix, plane/frequency/scale
% mismatch, SWE fit residual, probe).
% Paired quantity: Delta = sign(d2)*sqrt(|d2|), d2 = eI^2 - eE^2. The common floor cancels in it; it measures
% what the class-dependent embedding removes. Quadrature subtraction sqrt(eE^2 - floor^2) is not used as the
% main metric: the floor differs from element to element and is correlated with the model field.
fl = struct();
for ip = 1:numel(polsInR)
    ii = strcmp({R.pol},polsInR{ip}) & [R.cls]==3;
    if any(ii), fl.(polsInR{ip}) = sqrt(mean([R(ii).eE].^2)); else, fl.(polsInR{ip}) = NaN; end
end
fprintf('\nError floor (rms of the centre elements): ');
for ip = 1:numel(polsInR), fprintf('%s = %.3f   ',polsInR{ip},fl.(polsInR{ip})); end
fprintf('\n');
fprintf('\n   el  class   pol |  eE     eI   | floor | Delta=sqrt(eI^2-eE^2) | eE above floor (info only)\n');
for i = 1:numel(R)
    d2 = R(i).eI^2 - R(i).eE^2;
    R(i).d2 = d2;
    fq = fl.(R(i).pol);
    ex = R(i).eE^2 - fq^2;
    if isnan(fq),  exTxt = '   n/a';
    elseif ex < 0, exTxt = sprintf('<0 (%.3f < floor)',R(i).eE);
    else,          exTxt = sprintf('%.3f',sqrt(ex));
    end
    fprintf('  %3d  %-6s  %s | %.3f  %.3f | %.3f | %+.3f                 | %s\n', R(i).el,clsName{R(i).cls},R(i).pol,R(i).eE,R(i).eI,fq,sign(d2)*sqrt(abs(d2)),exTxt);
end
fprintf('\nPaired class effect (mean of eI^2 - eE^2 per class, positive = embedding helps):\n');
fprintf('  class   files  mean(eI^2-eE^2)  Delta=sqrt(.)  #positive  std over files\n');
for cl = 1:3
    ii = [R.cls] == cl;
    if ~any(ii), continue; end
    dd = [R(ii).d2];  md = mean(dd);
    fprintf('  %-6s  %3d    %+.5f        %+.3f         %2d/%2d       %.5f\n', clsName{cl},nnz(ii),md,sign(md)*sqrt(abs(md)),nnz(dd>0),numel(dd),std(dd));
end
fprintf(['Reading: the centre std acts as the noise level of this metric (centre has no class effect by construction).\n' ...
         'A class mean clearly above it (and mostly positive) is a real class effect; the absolute errors stay dominated by the floor.\n']);

%% PLOT SELECTION
if isempty(plotElems)
    for cl = 1:3
        i1 = find([R.cls]==cl,1);
        if ~isempty(i1), plotElems(end+1) = R(i1).el; end %#ok<SAGROW>
    end
end

%% FIGURES
for n = plotElems
    ii = find([R.el]==n);
    if isempty(ii), continue; end
    np = numel(ii);

    % near-field maps on the scan plane: measured, embedded, identical, phase difference
    figure('Name',sprintf('E%02d (%s): near field on the scan plane',n,clsName{R(ii(1)).cls}),'Position',[40 40 1400 330*np+60]);
    for q = 1:np
        r = R(ii(q));
        ref = max(abs(r.Gm(:)));
        panels = {r.Gm, r.GE, r.GI};  ttl = {'measured','embedded model','identical-element model'};
        for j = 1:3
            subplot(np,4,4*(q-1)+j);
            imagesc(r.xs,r.ys,20*log10(max(abs(panels{j})/ref,1e-4))); axis xy equal tight; caxis([-30 0]); colorbar;
            colormap(gca,'jet'); hold on; plot(r.xel,r.yel,'wx','MarkerSize',9,'LineWidth',1.5);
            title(sprintf('%s |E| [dB], %s-pol',ttl{j},r.pol)); xlabel('x [mm]'); ylabel('y [mm]');
        end
        subplot(np,4,4*(q-1)+4);
        P = angle(r.Gm./r.GE)*180/pi;  P(abs(r.Gm) < ref*10^(-maskDB/20)) = NaN;
        imagesc(r.xs,r.ys,P,'AlphaData',~isnan(P)); axis xy equal tight; caxis([-90 90]); colorbar; colormap(gca,'jet');
        hold on; plot(r.xel,r.yel,'wx','MarkerSize',9,'LineWidth',1.5);
        title('phase meas - embedded [deg]'); xlabel('x [mm]'); ylabel('y [mm]');
    end

    % cuts through the nominal element position
    figure('Name',sprintf('E%02d (%s): cuts',n,clsName{R(ii(1)).cls}),'Position',[40 40 1400 300*np+60]);
    for q = 1:np
        r = R(ii(q));
        [~,iyc] = min(abs(r.ys-r.yel));  [~,ixc] = min(abs(r.xs-r.xel));
        ref = max(abs(r.Gm(:)));
        cutX = {r.Gm(iyc,:).', r.GE(iyc,:).', r.GI(iyc,:).'};  cutY = {r.Gm(:,ixc), r.GE(:,ixc), r.GI(:,ixc)};
        sty = {'k-o','b-','-.'};  col = {[0 0 0],[0 0 1],[0.85 0.33 0.10]};
        for j = 1:2
            if j == 1, cuts = cutX; ax = r.xs(:); lab = sprintf('x [mm]  (cut y = %.1f mm)',r.ys(iyc));
            else,      cuts = cutY; ax = r.ys(:); lab = sprintf('y [mm]  (cut x = %.1f mm)',r.xs(ixc)); end
            subplot(np,4,4*(q-1)+j); hold on; grid on;
            for t = 1:3, plot(ax,20*log10(max(abs(cuts{t})/ref,1e-4)),sty{t},'Color',col{t},'MarkerSize',3,'LineWidth',1.2); end
            ylim([-30 3]); xlabel(lab); ylabel(sprintf('|E| rel. to meas. peak [dB], %s',r.pol));
            if q == 1 && j == 1, legend('measured','embedded','identical','Location','south'); end
            subplot(np,4,4*(q-1)+2+j); hold on; grid on;
            p0 = unwrap(angle(cuts{1}))*180/pi;
            plot(ax,p0,sty{1},'Color',col{1},'MarkerSize',3);
            for t = 2:3
                pt = unwrap(angle(cuts{t}))*180/pi;  pt = pt - 360*round(mean(pt-p0)/360);
                plot(ax,pt,sty{t},'Color',col{t},'LineWidth',1.2);
            end
            xlabel(lab); ylabel(sprintf('phase [deg], %s',r.pol));
        end
    end

    % sensitivity: error versus measurement frequency and plane offset (embedded model)
    figure('Name',sprintf('E%02d (%s): sensitivity',n,clsName{R(ii(1)).cls}),'Position',[40 40 450*np+60 420]);
    for q = 1:np
        r = R(ii(q));
        if r.cmp == 'x', cc = 1; else, cc = 2; end
        mapE = zeros(numel(zList),numel(fv));
        for iz = 1:numel(zList)
            rmz = [r.rmBase, (zProbe+zList(iz))*ones(size(r.rmBase,1),1)]/s;
            [Ex,Ey] = evalEl(Nel,k,c,r.Qemb,rmz);
            if cc == 1, cz = Ex; else, cz = Ey; end
            mapE(iz,:) = vecnorm(r.Z - cz*((cz'*r.Z)/(cz'*cz)),2,1)./vecnorm(r.Z,2,1);
        end
        subplot(1,np,q);
        imagesc(fvGHz,zList,mapE); axis xy; colorbar; caxis([0 1]); colormap(gca,'jet'); hold on;
        [~,im] = min(mapE(:));  [iz0,if0] = ind2sub(size(mapE),im);
        plot(fv(iF)/1e9,zShift,'wo','MarkerSize',8,'LineWidth',1.5);
        plot(fvGHz(if0),zList(iz0),'w*','MarkerSize',9,'LineWidth',1.5);
        title(sprintf('E%02d %s-pol (comp %s): rel. error, min %.2f at %.2f GHz, zShift %g mm',n,r.pol,r.cmp,mapE(im),fvGHz(if0),zList(iz0)));
        xlabel('measurement frequency [GHz]'); ylabel('zShift [mm]');
    end
end

% summary: error per element / polarisation, and versus frequency
figure('Name','Summary: embedded vs identical-element model','Position',[40 40 1400 450]);
subplot(1,2,1);
bar([[R.eE].', [R.eI].']); grid on; ylabel('relative error ||m - a c|| / ||m||'); legend('embedded','identical','Location','best');
lbl = arrayfun(@(x) sprintf('E%02d %s %s',x.el,x.pol,clsName{x.cls}(1:min(3,end))),R,'UniformOutput',false);
set(gca,'XTick',1:numel(R),'XTickLabel',lbl,'XTickLabelRotation',60); title(sprintf('f = %.2f GHz, zShift = %g mm',fv(iF)/1e9,zShift));
subplot(1,2,2); hold on; grid on;
cols = lines(max(numel(plotElems),1));
for t = 1:numel(plotElems)
    ii = find([R.el]==plotElems(t),1);
    plot(fvGHz,R(ii).epsFE,'-','Color',cols(t,:),'LineWidth',1.4);
    plot(fvGHz,R(ii).epsFI,'--','Color',cols(t,:),'LineWidth',1.1);
end
xline(fEq/1e9,':k'); xline(fv(iF)/1e9,'-.k'); ylim([0 1]);
legendTxt = {};
for t = 1:numel(plotElems)
    ii = find([R.el]==plotElems(t),1);
    legendTxt = [legendTxt, {sprintf('E%02d %s emb.',plotElems(t),R(ii).pol), sprintf('E%02d %s ident.',plotElems(t),R(ii).pol)}]; %#ok<AGROW>
end
legend(legendTxt,'Location','best'); xlabel('measurement frequency [GHz]'); ylabel('relative error');
title('error vs frequency (dotted: fEq, dash-dot: used)');

% paired class effect: eI^2 - eE^2 per file (common floor cancels)
figure('Name','Paired class effect (floor cancelled)','Position',[40 40 1100 420]);
d2all = [R.eI].^2 - [R.eE].^2;
clr = [0.85 0.33 0.10; 0.93 0.69 0.13; 0.30 0.50 0.80];
hold on; grid on;
for cl = 1:3
    ii = find([R.cls]==cl);
    if isempty(ii), continue; end
    bar(ii,d2all(ii),'FaceColor',clr(cl,:));
end
yline(0,'k-');
ii3 = [R.cls]==3;
if any(ii3)
    sd = std(d2all(ii3));
    yline(sd,'k:');  yline(-sd,'k:'); % centre scatter = noise level of this metric
end
set(gca,'XTick',1:numel(R),'XTickLabel',lbl,'XTickLabelRotation',60);
ylabel('e_I^2 - e_E^2   (>0: embedding helps)');
title('class effect with the common error floor removed (dotted: \pm centre std)');
legend(clsName(unique([R.cls])),'Location','best');

%% LOCAL FUNCTIONS
function s = libLabel(files)
% library patch(es) of an element as text, e.g. 'p01' (several files for interiorMode = 'avg')
    s = '';
    for q = 1:numel(files)
        a = floor((files(q)-1)/4);  b = mod(files(q)-1,4);
        s = [s sprintf('p%d%d ',a,b)]; %#ok<AGROW>
    end
    s = strtrim(s);
end

function M = loadMeas(fn,conjMeas)
% measurement file: positions [x y] mm (serpentine order), frequencies [Hz], CpxData (K x nFreq x 2) = Re, Im
    S = load(fn);
    M.pos = S.positions;
    M.f   = S.frequencies(:);
    M.Z   = S.CpxData(:,:,1) + 1j*S.CpxData(:,:,2);
    if conjMeas, M.Z = conj(M.Z); end
end

function G = toGrid(v,jx,jy,ny,nx)
% scan-point vector -> ny x nx matrix (rows = y, columns = x); 
    G = zeros(ny,nx);
    G(sub2ind([ny nx],jy,jx)) = v;
end

function [Ex,Ey] = evalEl(N,k,c,Qc,rm)
% model field of an element: SWE coefficients Qc (centred on the element) at points rm (K x 3, mm, rel. to the element)
    K = size(rm,1);
    A = elementOpXYZ(N,k,c,rm);
    E = A*Qc;
    Ex = E(1:K);  Ey = E(K+1:2*K);
end

function [e,a,rho] = fitErr(m,cv)
% best complex scale a (m ~ a*cv): relative error, scale and normalised complex correlation
    a   = (cv'*m)/(cv'*cv);
    e   = norm(m-a*cv)/norm(m);
    rho = abs(cv'*m)/(norm(cv)*norm(m));
end

function [xp,yp] = holoCentre(xs,ys,G,fq,zmm)
% angular-spectrum back-projection of the scanned plane to the aperture (e^{+j w t}: back-propagation exp(+j kz z)),
% power centroid of the -3 dB (field 0.7) region of |E_aperture|. xs, ys in mm (uniform), G(iy,ix).
    n  = size(G,1);  np = 256;  dx = (xs(2)-xs(1))*1e-3;
    kk = 2*pi*fq/299792458;
    w1 = 0.5-0.5*cos(2*pi*(0:n-1).'/(n-1));  w = w1*w1.';
    Gp = zeros(np);  Gp(1:n,1:n) = G.*sqrt(w);
    Sp = fft2(Gp);
    kx = 2*pi*[0:np/2-1, -np/2:-1]/(np*dx);
    [KX,KY] = meshgrid(kx,kx);
    kz2 = kk^2-KX.^2-KY.^2;
    Hb  = exp(1j*sqrt(max(kz2,0))*zmm*1e-3).*(kz2 > 0);
    B   = abs(ifft2(Sp.*Hb));  B = B(1:n,1:n);
    mk  = B >= 0.7*max(B(:));
    [X,Y] = meshgrid(xs,ys);
    w2 = B(mk).^2;
    xp = sum(X(mk).*w2)/sum(w2);  yp = sum(Y(mk).*w2)/sum(w2);
end

function A = elementOpXYZ(N,k,c,rm)
% SWE centred at the origin, evaluated at rm (K x 3, mm); CARTESIAN components stacked [Ex; Ey; Ez] (3K x J)
    rr = vecnorm(rm,2,2);
    tt = acos(rm(:,3)./rr);
    tt = min(max(tt,1e-6),pi-1e-6);                    % stay off the z axis (pole)
    ff = atan2(rm(:,2),rm(:,1));
    [Fr,Ft,Fp] = swfModes(N,k,rr*1e-3,tt,ff,c);
    fx = sin(tt).*cos(ff).*Fr + cos(tt).*cos(ff).*Ft - sin(ff).*Fp;
    fy = sin(tt).*sin(ff).*Fr + cos(tt).*sin(ff).*Ft + cos(ff).*Fp;
    fz = cos(tt).*Fr - sin(tt).*Ft;
    A = [fx; fy; fz];
end

function w = nDegVec(N)
% spherical-wave degree n of every mode j = 1..2N(N+2) (odd j: TE, even j: TM)
    J = 2*N*(N+2);  pp = (1:J).';  sM = 2-mod(pp,2);
    w = floor(sqrt((pp-sM)/2+1));
end

function Q = fitW(A,E,lambda,wj)
% ridge fit with a per-mode penalty weight wj (J x 1)
    J  = size(A,2);
    sc = 1./max(vecnorm(A,2,1),realmin);
    As = A.*sc;
    x  = [As; lambda*normest(As,1e-2)*diag(wj)] \ [E; zeros(J,size(E,2))];
    Q  = x.*sc.';
end

function nm = patchName(ixy,firstIsX)
    if firstIsX, nm = sprintf('NF_p%d%d.txt',ixy(1),ixy(2));
    else,        nm = sprintf('NF_p%d%d.txt',ixy(2),ixy(1)); end
end

function lst = mapIdx(n,N,mode)
% index n (0..N-1) of the big array -> 4x4 index/indices (0..3)
    if n == 0,        lst = 0;
    elseif n == N-1,  lst = 3;
    else
        switch mode
            case 'half',   lst = 1 + (n > (N-1)/2);
            case 'single', lst = 1;
            case 'avg',    lst = [1 2];
            otherwise, error('unknown interiorMode %s',mode);
        end
    end
end

function L = loadLib(fn,org,rmin)
% Library field in spherical components about the box centre 'org' [mm]; points relative to org.
    raw = readmatrix(fn,'NumHeaderLines',2);
    X = raw(:,1:3);
    E = raw(:,4:2:9)+1j*raw(:,5:2:9);
    Xc  = X-org;
    rho = vecnorm(Xc,2,2);
    th  = acos(Xc(:,3)./rho);
    ph  = atan2(Xc(:,2),Xc(:,1));
    rh  = Xc./rho;
    thh = [cos(th).*cos(ph),cos(th).*sin(ph),-sin(th)];
    phh = [-sin(ph),cos(ph),zeros(size(ph))];
    Er = sum(E.*rh,2);  Et = sum(E.*thh,2);  Ep = sum(E.*phh,2);
    r   = rho*1e-3;
    sel = surfaceSel(X,Er,Et,Ep,r,rmin);
    L.r  = r(sel);   L.th = th(sel);   L.ph = ph(sel);
    L.P  = Xc(sel,:);
    L.E  = [Er(sel);Et(sel);Ep(sel)];
    L.K  = nnz(sel);
end

function sel = surfaceSel(xyz,Er,Et,Ep,r,rmin)
% box-surface points with non-zero field and r >= rmin
    nz = sqrt(abs(Er).^2+abs(Et).^2+abs(Ep).^2)>0;
    if ~any(nz), sel = false(size(r)); return; end
    xl = [min(xyz(nz,1)),max(xyz(nz,1))];
    yl = [min(xyz(nz,2)),max(xyz(nz,2))];
    zl = [min(xyz(nz,3)),max(xyz(nz,3))];
    onSurf = abs(xyz(:,1)-xl(1))<1e-9 | abs(xyz(:,1)-xl(2))<1e-9 | abs(xyz(:,2)-yl(1))<1e-9 | abs(xyz(:,2)-yl(2))<1e-9 | abs(xyz(:,3)-zl(1))<1e-9 | abs(xyz(:,3)-zl(2))<1e-9;
    sel = onSurf & nz & r>=rmin;
end

function A = elementOp(N,k,c,Ppos,th,ph,cen)
% SWE centred at cen = [x y] mm (same frame as Ppos), evaluated at Ppos [mm];
% components in the (r,theta,phi) frame of the points (th,ph).
    st = sin(th); ct = cos(th);
    sp = sin(ph); cp = cos(ph);
    rel = [Ppos(:,1)-cen(1), Ppos(:,2)-cen(2), Ppos(:,3)];
    rr = vecnorm(rel,2,2);
    tt = acos(rel(:,3)./rr);
    ff = atan2(rel(:,2),rel(:,1));
    [Fr,Ft,Fp] = swfModes(N,k,rr*1e-3,tt,ff,c);
    fx = sin(tt).*cos(ff).*Fr + cos(tt).*cos(ff).*Ft - sin(ff).*Fp;
    fy = sin(tt).*sin(ff).*Fr + cos(tt).*sin(ff).*Ft + cos(ff).*Fp;
    fz = cos(tt).*Fr - sin(tt).*Ft;
    A = [ st.*cp.*fx + st.*sp.*fy + ct.*fz; ct.*cp.*fx + ct.*sp.*fy - st.*fz; -sp.*fx + cp.*fy ];
end

function e = relL2c(Ef,Eg)
    e = norm(Ef-Eg)/max(norm(Eg),realmin);
end