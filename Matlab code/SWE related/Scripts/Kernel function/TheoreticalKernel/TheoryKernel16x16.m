% Large-array kernel (Nx x Nx) from 4x4 single-element near-field data.
%
% Builds the SWE kernel K = T*W of an Nx x Nx array (default 16x16) from the 16
% single-element near fields of the 4x4 library. Each element of the big array is
% assigned library patch(es) (corner, edge or interior, see interiorMode), fitted with
% an element-centred SWE of order Nel (chosen by held-out residual on the +x face),
% re-centred on its position in the big array, evaluated on an observation sphere and
% refitted in the array-centred SWE (order Nk from the array radius) to give the
% element transfer T. W holds the plane-wave phase weights of the synthetic scan
% states (theta 0..90, phi 0..360 in 5 deg steps). The same is done for an
% identical-element kernel (average of the four inner patches in every element,
% SWE form of AF x EEP). Both kernels are then evaluated in the far field, in the
% near field and against the analytic AF x EEP built from the CST single-element
% far field.
%
% Data:      folder4 = 4x4 single-element exports, e.g. 'Broadside 4by4/NF_p12.txt'
%            eepFile = single-element far field, 'FF_single.txt' (|E| in dB, 5 deg grid)
% Settings:  Nx, d, interiorMode, firstIsX, org4, rmin4, NelList, NelOverride, pFit,
%            lamB, lambda, NkOverride, NkMargin, rPatch, sphereSafety, afRefFiles,
%            doPlots, showStates, ffStepTh, rff, nfN, chunk, eepFile, eepPhiOffset
% Produces:  figures: theoretical kernel |K|, singular values, Nel selection, transfer
%            matrix |T|; with doPlots: far-field cuts, (u,v) maps, scan performance,
%            embedded vs identical-element comparison, near-field plane and x-z cut;
%            with Nx = 4: near field on the library top face (measured vs kernel);
%            console: library files used, Nel training/held-out residuals, library fit
%            residual, neighbour-translation test, Nk and sphere radius, array-SWE
%            fit error, kernel norm and sigma_1, embedded vs identical kernel
%            difference, pointing error, scan loss, off-beam lobe level, kernel vs
%            AF x EEP statistics, Nx = 4 end-to-end error
% Needs:     loadLib, surfaceSel, patchName, mapIdx, idx3, nDegVec, elementOp, fitW,
%            fitMulti, relL2c, relL2abs, eepLookup, evalSWE, nfMag, swfModes
% Notes:     Set Nx = 4 for the end-to-end check against the coherent sum of the 16
%            measured files. rmin4 is in metres, all positions in mm. firstIsX sets the
%            file index order (NF_p<a><b>). The sphere radius is at least
%            sphereSafety*R_array and keeps every element centre at least as far from
%            the sphere as the closest library point, since the element SWE is only
%            constrained by data from that distance on. The far-field/near-field
%            visualisation needs the chosen showStates to exist in the scan grid.
%            Nel is selected on a held-out face of the same library, not on
%            independent data.
% Related:   KernelTheory, NearFieldSWE, ErrorHeatmaps

clear; clc; close all;

%% SETTINGS
f  = 15e9;  c0 = 299792458;  k = 2*pi*f/c0;  c = 4;      % e^{+j w t} -> h_n^(2)
Nx  = 16;                       % array is Nx x Nx   (set 4 for an end-to-end check)
P   = Nx^2;
d   = 11e-3;  dmm = 1e3*d;      % pitch
interiorMode = 'half';          % 'half' | 'single' | 'avg'
folder4  = 'Broadside 4by4';
firstIsX = true;                % file NF_p<a><b>: true -> a = x index, b = y index (confirmed by power centroids)
org4     = [1.5*dmm 1.5*dmm 0.133];   % mm, box centre of the 4x4 files
rmin4    = 0;                   % [m] keep library points with r >= rmin4  (METRES, not mm)

NelList     = [1 2 3 4 5 6 8 10 12 14 16 18 20 24 28 35];     % element SWE orders to compare
NelOverride = [];               % [] -> choose by held-out residual (+x face); 6 = default from the sweeps
pFit        = 4;                % degree-penalty exponent of the element fit (0 = uniform ridge as in v1)
lamB        = 1e-3;             % element SWE regularisation
lambda      = 1e-6;             % array SWE regularisation
NkOverride  = [];               % [] -> Nk = ceil(k*R_array) + NkMargin
NkMargin    = 6;
rPatch      = 6;                % [mm] extra radius of a patch around its centre
sphereSafety = 1.1;             % observation sphere radius >= sphereSafety*R_array

% identical-element kernel (SWE form of AF x EEP): library files whose fields are averaged and used for every element
afRefFiles = [1 1; 1 2; 2 1; 2 2];                % (a,b) of the four inner patches
afRef = afRefFiles(:,1)*4 + afRefFiles(:,2) + 1;  % linear file indices

% visualisation of the kernel (far-field scans, near-field reconstructions)
doPlots    = true;
showStates = [0 0; 10 10; 20 20; 30 30]; % [theta phi] scan states to show (must exist in the scan grid below)
ffStepTh   = 1;                 % [deg] theta step of the far-field grid (phi step 1 deg), theta = 0..90
rff        = 50;                % [m] far-field evaluation radius (>> 2*D^2/lambda)
nfN        = 60;                % points per side of the near-field maps (even, to avoid the z axis)
chunk      = 500;               % points per swfModes call (memory)

% single-element embedded element pattern (CST far field) for the AF x EEP comparison
eepFile      = 'FF_single.txt'; % Abs(E) in dB, theta -180..175, phi -90..90 (5 deg)
eepPhiOffset = 0;               % [deg] rotate the EEP about z if the single-element run has a different orientation
                                %       than the NF library (try 90 only if the phi = 0 / 90 cuts look swapped)

% unique synthetic plane-wave scan states [theta,phi] in degrees
[TH,PH] = ndgrid(10:5:90, 0:5:360);
th0 = [0; TH(:)];  ph0 = [0; PH(:)];
S   = numel(th0);
u0  = sind(th0).*cosd(ph0);
v0  = sind(th0).*sind(ph0);

%% LOAD SINGLE-ELEMENT EEP (CST far field)
if ~isfile(eepFile), error('EEP file missing: %s',eepFile); end
rawE = readmatrix(eepFile,'NumHeaderLines',2);
thT = unique(rawE(:,1));  phT = unique(rawE(:,2));
GT  = zeros(numel(thT),numel(phT));
[~,it] = ismember(rawE(:,1),thT);  [~,jt] = ismember(rawE(:,2),phT);
GT(sub2ind(size(GT),it,jt)) = 10.^(rawE(:,3)/20);        % linear |E| (-200 dB -> ~0)
EEPint = griddedInterpolant({thT,phT},GT,'linear','nearest');
eep0   = eepLookup(EEPint,0,0);                          % broadside value (normalisation)

%% ELEMENT POSITIONS AND LIBRARY ASSIGNMENT
[IX,IY] = ndgrid(0:Nx-1,0:Nx-1);
idxA = [IX(:),IY(:)];                    % (ix,iy), ix varies fastest
off  = (idxA-(Nx-1)/2)*dmm;              % mm, element centres rel. to array centre

elFiles = cell(P,1);                     % linear file indices (a*4+b+1) averaged for element p
for p = 1:P
    la = mapIdx(idxA(p,1),Nx,interiorMode);
    lb = mapIdx(idxA(p,2),Nx,interiorMode);
    [LA,LB] = ndgrid(la,lb);
    elFiles{p} = (LA(:)*4 + LB(:) + 1).';
end
used = unique([elFiles{:}]);
fprintf('Library files used (%d of 16), interiorMode = %s:\n',numel(used),interiorMode);
for f1 = used
    a = floor((f1-1)/4);  b = mod(f1-1,4);
    n1 = sum(cellfun(@(v) any(v==f1),elFiles));
    fprintf('  %s : in the list of %d elements\n',patchName([a b],firstIsX),n1);
end

%% LOAD LIBRARY (all 16 files: needed for the translation test and for Nx = 4)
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
K4 = lib.K;
fprintf('Library box: %d points, closest to box centre %.1f mm, farthest %.1f mm\n', K4,min(vecnorm(lib.P,2,2)),max(vecnorm(lib.P,2,2)));

% closest library point to the centre of each used patch: the element SWE is constrained by data from this distance on
dLib = zeros(1,numel(used));
for j = 1:numel(used)
    cj = pat(used(j),:);
    dLib(j) = min(vecnorm([lib.P(:,1)-cj(1), lib.P(:,2)-cj(2), lib.P(:,3)],2,2));
end
dLibMin = min(dLib);
fprintf('Closest library point to the centre of a used patch: %.1f mm (k*d = %.1f)\n',dLibMin,k*dLibMin*1e-3);

%% ELEMENT SWE ORDER: held-out +x face, complex residual 
ho = lib.P(:,1) >= max(lib.P(:,1))-1e-6;  tr = ~ho;
itr = idx3(tr,K4);  iho = idx3(ho,K4);
valRes = zeros(numel(NelList),1);  trRes = valRes;
for iN = 1:numel(NelList)
    Nel = NelList(iN);
    wj  = nDegVec(Nel).^pFit;
    rt = zeros(1,numel(used));  rv = rt;
    for j = 1:numel(used)
        f1 = used(j);
        A4 = elementOp(Nel,k,c,lib.P,lib.th,lib.ph,pat(f1,:));
        q1 = fitW(A4(itr,:),EL(itr,f1),lamB,wj);
        rt(j) = relL2c(A4(itr,:)*q1,EL(itr,f1));
        rv(j) = relL2c(A4(iho,:)*q1,EL(iho,f1));
    end
    trRes(iN) = mean(rt);  valRes(iN) = mean(rv);
    fprintf('Nel %2d: training residual %.4f | held-out residual %.4f\n',Nel,trRes(iN),valRes(iN));
end
if isempty(NelOverride)
    [~,ib] = min(valRes);  bestNel = NelList(ib);
else
    bestNel = NelOverride;
end
fprintf('\nUsing Nel = %d, pFit = %g, lamB = %.0e.\n',bestNel,pFit,lamB);

%% FINAL ELEMENT FITS (all points, all 16 files, each centred on its own patch)
Jel = 2*bestNel*(bestNel+2);
wjB = nDegVec(bestNel).^pFit;
Q = zeros(Jel,nF);  resFull = zeros(1,nF);
for f1 = 1:nF
    A4 = elementOp(bestNel,k,c,lib.P,lib.th,lib.ph,pat(f1,:));
    Q(:,f1) = fitW(A4,EL(:,f1),lamB,wjB);
    resFull(f1) = relL2c(A4*Q(:,f1),EL(:,f1));
end
fprintf('Library fit residual at Nel = %d: complex mean %.4f, max %.4f\n',bestNel,mean(resFull),max(resFull));

%% NEIGHBOUR-TRANSLATION TEST (library only): patch (a,b) re-centred on the neighbouring patch vs measured neighbour
errX = nan(3,4);  errY = nan(4,3);
for a = 0:3
    for b = 0:3
        f1 = a*4+b+1;
        if a < 3
            g = (a+1)*4+b+1;
            Ap = elementOp(bestNel,k,c,lib.P,lib.th,lib.ph,pat(g,:));
            errX(a+1,b+1) = relL2c(Ap*Q(:,f1),EL(:,g));
        end
        if b < 3
            g = a*4+b+2;
            Ap = elementOp(bestNel,k,c,lib.P,lib.th,lib.ph,pat(g,:));
            errY(a+1,b+1) = relL2c(Ap*Q(:,f1),EL(:,g));
        end
    end
end
fprintf('Translation test (patch -> neighbour, complex rel. error):\n  +x neighbour: mean %.3f, min %.3f, max %.3f\n  +y neighbour: mean %.3f, min %.3f, max %.3f\n', ...
    mean(errX(:),'omitnan'),min(errX(:)),max(errX(:)),mean(errY(:),'omitnan'),min(errY(:)),max(errY(:)));

%% GEOMETRY-DRIVEN CHOICES: Nk and observation sphere
Rcen = max(vecnorm(off,2,2));
Rarr = Rcen + rPatch;
Rs   = max(sphereSafety*Rarr, Rcen + dLibMin);        % no element centre closer to the sphere than dLibMin
if isempty(NkOverride), Nk = ceil(k*Rarr*1e-3) + NkMargin; else, Nk = NkOverride; end
npts = 2*(Nk+1)^2;
fprintf('Source radius %.1f mm (kR = %.1f) -> Nk = %d;  sphere radius %.1f mm, %d points\n',Rarr,k*Rarr*1e-3,Nk,Rs,npts);
fprintf('Ak will be about %d x %d complex (%.2f GB)\n',3*npts,2*Nk*(Nk+2),16*3*npts*2*Nk*(Nk+2)/1e9);

ii = (0:npts-1).' + 0.5;                             
th = acos(1-2*ii/npts);
ph = mod(pi*(1+sqrt(5))*ii,2*pi);
Ppos = Rs*[sin(th).*cos(ph), sin(th).*sin(ph), cos(th)];
rho  = Rs*ones(npts,1);
K    = npts;

dmin = inf;
for p = 1:P
    dmin = min(dmin,min(vecnorm([Ppos(:,1)-off(p,1),Ppos(:,2)-off(p,2),Ppos(:,3)],2,2)));
end
fprintf('Closest sphere point to any element centre: %.1f mm (library data constrain the element SWE from %.1f mm)\n',dmin,dLibMin);
if dmin < dLibMin - 1e-9
    warning('Sphere points closer to an element centre (%.1f mm) than the library data reach (%.1f mm).',dmin,dLibMin);
end

%% SYNTHETIC PLANE-WAVE EXCITATION (phase reference = element (0,0))
W = exp(-1j*k*d*(idxA(:,1)*u0.' + idxA(:,2)*v0.'));

%% ELEMENT FIELDS ON THE SPHERE (embedded and identical-element), ARRAY SWE FIT
Qid  = mean(Q(:,afRef),2);                            % identical element: average of the four inner patches
Eel  = zeros(3*K,P);  EelI = zeros(3*K,P);
for p = 1:P
    A = elementOp(bestNel,k,c,Ppos,th,ph,off(p,:));   % element SWE re-centred on element p of the big array
    Eel(:,p)  = A*mean(Q(:,elFiles{p}),2);
    EelI(:,p) = A*Qid;
end
[Fr,Ft,Fp] = swfModes(Nk,k,rho*1e-3,th,ph,c);
Ak = [Fr;Ft;Fp];  clear Fr Ft Fp
Tt = fitMulti(Ak,Eel,lambda);
Kt = Tt*W;

eTr = zeros(1,P);
for p = 1:P, eTr(p) = relL2c(Ak*Tt(:,p),Eel(:,p)); end
fprintf('Array-SWE truncation/fit error of the element fields (Nk = %d): median %.4f, max %.4f\n',Nk,median(eTr),max(eTr));
sv = svd(Kt,'econ');
fprintf('Kernel: ||K||_F = %.4e, sigma_1 = %.4e, size %d x %d\n',norm(Kt,'fro'),sv(1),size(Kt,1),size(Kt,2));

%% IDENTICAL-ELEMENT KERNEL (AF x EEP in SWE form): same element field everywhere, only re-centred
TtI = fitMulti(Ak,EelI,lambda);
KtI = TtI*W;
eTrI = zeros(1,P);
for p = 1:P, eTrI(p) = relL2c(Ak*TtI(:,p),EelI(:,p)); end
fprintf('Identical-element kernel: array-SWE fit error median %.4f, max %.4f\n',median(eTrI),max(eTrI));
svI = svd(KtI,'econ');

% kernel-level difference, per scan state
dKern = zeros(S,1);
for s = 1:S, dKern(s) = norm(Kt(:,s)-KtI(:,s))/norm(Kt(:,s)); end
fprintf('Embedded vs identical-element kernel: ||dK||/||K|| median %.3f, max %.3f (over %d states)\n', ...
        median(dKern),max(dKern),S);

%% END-TO-END CHECK (Nx = 4): kernel evaluated on the library box vs coherent sum of the 16 measured files
if Nx == 4
    fprintf('\n--- Nx = 4 end-to-end check on the library box ---\n');
    fileOfEl = idxA(:,1)*4 + idxA(:,2) + 1;
    Em = EL(:,fileOfEl);                                   % measured single-element fields, element order of idxA
    [Fr,Ft,Fp] = swfModes(Nk,k,lib.r,lib.th,lib.ph,c);     % box centre = array centre for Nx = 4
    Alib = [Fr;Ft;Fp];  clear Fr Ft Fp
    for sIdx = unique([1, find(th0==30 & ph0==0,1), find(th0==60 & ph0==0,1), find(th0==40 & ph0==45,1)])
        Emeas = Em*W(:,sIdx);
        Eth   = Alib*Kt(:,sIdx);
        fprintf('  scan state (%g,%g): complex error %.3f | |E| error %.3f\n',th0(sIdx),ph0(sIdx), relL2c(Eth,Emeas),relL2abs(Eth,Emeas,K4));
    end
    eAll = zeros(1,S);
    for s = 1:S, eAll(s) = relL2c(Alib*Kt(:,s),Em*W(:,s)); end
    fprintf('  all %d scan states: complex error median %.3f, max %.3f\n',S,median(eAll),max(eAll));

    if doPlots
        % near field on the top face of the library box: measured coherent sum vs kernel vs difference
        top = find(abs(lib.P(:,3)-max(lib.P(:,3))) < 1e-6);
        [~,o] = sortrows([lib.P(top,2), lib.P(top,1)]);   top = top(o);        % y slowest, x fastest
        nG = round(sqrt(numel(top)));
        xg = lib.P(top(1:nG),1);  yg = lib.P(top(1:nG:end),2);
        mag = @(v) sqrt(abs(v(top)).^2 + abs(v(top+K4)).^2 + abs(v(top+2*K4)).^2);
        nCmp = min(3,size(showStates,1));
        figure('Name','Nx=4: near field on library top face','Position',[40 40 1200 800]);
        for i = 1:nCmp
            s = find(th0==showStates(i,1) & ph0==showStates(i,2),1);
            Emeas = Em*W(:,s);  Eth = Alib*Kt(:,s);
            Mm = reshape(mag(Emeas),nG,nG).';  Mt = reshape(mag(Eth),nG,nG).';
            Md = reshape(mag(Eth-Emeas),nG,nG).';  ref = max(Mm(:));
            subplot(nCmp,3,3*i-2); imagesc(xg,yg,20*log10(max(Mm/ref,1e-4))); axis xy equal tight; caxis([-40 0]); colorbar;
            title(sprintf('measured |E|, (%g,%g)',th0(s),ph0(s))); xlabel('x [mm]'); ylabel('y [mm]');
            subplot(nCmp,3,3*i-1); imagesc(xg,yg,20*log10(max(Mt/ref,1e-4))); axis xy equal tight; caxis([-40 0]); colorbar;
            title('kernel |E|'); xlabel('x [mm]');
            subplot(nCmp,3,3*i);   imagesc(xg,yg,20*log10(max(Md/ref,1e-4))); axis xy equal tight; caxis([-40 0]); colorbar;
            title('|E_{kernel}-E_{meas}| rel. to measured max'); xlabel('x [mm]');
        end
    end
end

%% FIGURES
figure('Name','Theoretical kernel');
imagesc(20*log10(max(abs(Kt)/max(abs(Kt(:))),1e-6))); caxis([-60 0]); colorbar;
xlabel('scan state'); ylabel('array SWE mode'); title(sprintf('|K| theory [dB], N_{el}=%d, N_k=%d',bestNel,Nk));

figure('Name','Singular values'); semilogy(sv,'-o'); grid on;
xlabel('index'); ylabel('\sigma_i(K)'); title('Theoretical kernel');

figure('Name','Nel selection'); semilogy(NelList,trRes,'-o',NelList,valRes,'-s'); grid on;
xlabel('N_{el}'); ylabel('library fit residual (complex)'); legend('training','held-out (+x face)','Location','best');

figure('Name','Transfer matrix');
imagesc(20*log10(max(abs(Tt)/max(abs(Tt(:))),1e-6))); caxis([-60 0]); colorbar;
xlabel('element'); ylabel('array SWE mode'); title('|T| theory');

%% VISUALISATION: far-field scans and near-field reconstructions from the theoretical kernel
if doPlots
    nShow = size(showStates,1);
    ss = zeros(1,nShow);
    for i = 1:nShow
        s_ = find(th0==showStates(i,1) & ph0==showStates(i,2),1);
        if isempty(s_), error('showStates row %d (%g,%g) is not in the scan grid',i,showStates(i,1),showStates(i,2)); end
        ss(i) = s_;
    end
    s0 = find(th0==0,1);                                     % broadside state (reference level)

    % far field on a (theta,phi) grid, theta <= 90 deg, ALL scan states
    thg = 0:ffStepTh:90;  phg = 0:1:360;
    nTh = numel(thg);  nPh = numel(phg);
    [TTg,PPg] = ndgrid(thg,phg);
    thE = max(TTg(:),0.1)*pi/180;  phE = PPg(:)*pi/180;      % theta = 0 evaluated at 0.1 deg (avoids the pole)
    fprintf('\nFar field: %d directions x %d scan states ... ',numel(thE),S); tic
    [~,EtF,EpF] = evalSWE(Nk,k,c,rff*ones(numel(thE),1),thE,phE,Kt,chunk);
    Mag = rff*sqrt(abs(EtF).^2+abs(EpF).^2);                 % (nTh*nPh) x S, |E|*r
    clear EtF EpF
    fprintf('%.0f s\n',toc);

    % windowed main-beam peak search + strongest lobe outside the main beam
    angToCmd = acosd(min(1, sind(TTg(:)).*sind(th0.').*cosd(PPg(:)-ph0.') + cosd(TTg(:)).*cosd(th0.')));  % nDir x S
    bwNull = asind(min(1, 1/(Nx*d*f/c0)));                  % broadside first-null half-width [deg] ~ lambda/(N d)
    win    = min(60, 1.5*bwNull./max(cosd(th0.'),0.2));     % 1 x S [deg]; main lobe widens as 1/cos(theta0)
    MagW = Mag;  MagW(angToCmd > win) = 0;                  % keep only the main-beam region
    [pkM,ipk] = max(MagW,[],1);                             % main-beam peak and position
    clear MagW
    thPk = TTg(ipk);  thPk = thPk(:);  phPk = PPg(ipk);  phPk = phPk(:);
    angErr = acosd(min(1, sind(thPk).*sind(th0).*cosd(phPk-ph0) + cosd(thPk).*cosd(th0)));
    lvl = 20*log10(pkM(:)/pkM(s0));
    MagO = Mag;  MagO(angToCmd <= 2*win) = 0;               % everything outside a guard region of 2x the window
    glLvl = 20*log10(max(max(MagO,[],1).',realmin)./pkM(:)); % strongest lobe outside main beam, dB re main beam
    clear MagO
    fprintf('Far field (theta <= %g): window %.1f deg at broadside, %.1f deg at theta0 = 60\n', thg(end),win(1),win(find(th0==60,1)));
    fprintf('  pointing error (windowed): median %.2f deg, max %.2f deg (grid %.1f deg x 5 deg)\n', median(angErr),max(angErr),ffStepTh);
    fprintf('  main-beam peak rel. to broadside: median at theta0 = 60: %.1f dB, min over all states %.1f dB\n', median(lvl(th0==60)),min(lvl));
    fprintf('  strongest lobe outside main beam (dB re main beam), max over phi per theta0:\n');
    for t0 = unique(th0.')
        fprintf('    theta0 = %2g: %6.1f dB\n',t0,max(glLvl(th0==t0)));
    end

    % kernel vs AF x EEP (FF_single) over the whole (theta,phi) grid, all scan states
    Ug = sind(TTg(:)).*cosd(PPg(:));  Vg = sind(TTg(:)).*sind(PPg(:));
    Gg = eepLookup(EEPint,TTg(:),PPg(:)-eepPhiOffset);
    AFEg = abs(exp(1j*k*d*(Ug*idxA(:,1).' + Vg*idxA(:,2).'))*W).*Gg/(P*eep0);   % nDir x S, 0 dB = broadside peak
    dK = 20*log10(max(Mag/pkM(s0),1e-6));  dA = 20*log10(max(AFEg,1e-6));
    med = nan(1,S);  p90 = nan(1,S);
    for s = 1:S
        m = dA(:,s) > -25 & TTg(:) <= 80; % compare only where AFxEEP is above -25 dB (avoid null depths)
        if ~any(m), continue; end
        dd = sort(abs(dK(m,s)-dA(m,s)));
        med(s) = median(dd);  p90(s) = dd(max(1,ceil(0.9*numel(dd))));
    end
    AFEw = AFEg;  AFEw(angToCmd > win) = 0; % same window as for the kernel
    lvlA = 20*log10(max(max(AFEw,[],1).',realmin)); % main-beam peak of AFxEEP rel. to broadside
    clear AFEw dK dA
    lo = th0 <= 50;
    fprintf('Kernel vs AF x EEP (|E| > -25 dB, theta <= 80): median |dB diff| %.2f (states theta0<=50: %.2f), 90th pct %.2f\n', median(med,'omitnan'),median(med(lo),'omitnan'),median(p90,'omitnan'));
    fprintf('  main-beam peak kernel - AFxEEP: median %.2f dB, theta0<=50: [%.2f, %.2f] dB, theta0 = 60: median %.2f dB\n', median(lvl-lvlA),min(lvl(lo)-lvlA(lo)),max(lvl(lo)-lvlA(lo)),median(lvl(th0==60)-lvlA(th0==60)));
    for i = 1:nShow
        fprintf('  scan (%g,%g): median %.2f dB, 90th pct %.2f dB, peak diff %.2f dB\n', th0(ss(i)),ph0(ss(i)),med(ss(i)),p90(ss(i)),lvl(ss(i))-lvlA(ss(i)));
    end

    % identical-element kernel (AF x EEP in SWE form): same far-field processing
    [~,EtI,EpI] = evalSWE(Nk,k,c,rff*ones(numel(thE),1),thE,phE,KtI,chunk);
    MagI = rff*sqrt(abs(EtI).^2+abs(EpI).^2);  clear EtI EpI
    MagW = MagI;  MagW(angToCmd > win) = 0;
    [pkI,ipkI] = max(MagW,[],1);  clear MagW
    thPkI = TTg(ipkI);  thPkI = thPkI(:);  phPkI = PPg(ipkI);  phPkI = phPkI(:);
    angErrI = acosd(min(1, sind(thPkI).*sind(th0).*cosd(phPkI-ph0) + cosd(thPkI).*cosd(th0)));
    lvlI = 20*log10(pkI(:)/pkI(s0));
    MagO = MagI;  MagO(angToCmd <= 2*win) = 0;
    glLvlI = 20*log10(max(max(MagO,[],1).',realmin)./pkI(:));  clear MagO

    % three-way comparison in dB (each normalised to its own broadside peak)
    dK  = 20*log10(max(Mag /pkM(s0),1e-6));
    dI  = 20*log10(max(MagI/pkI(s0),1e-6));
    dA  = 20*log10(max(AFEg,1e-6));
    medKI = nan(1,S);  medIA = nan(1,S);  medKA = nan(1,S);
    for s = 1:S
        m = max([dK(:,s),dI(:,s),dA(:,s)],[],2) > -25 & TTg(:) <= 80;
        if ~any(m), continue; end
        medKI(s) = median(abs(dK(m,s)-dI(m,s)));    % embedded kernel vs identical-element kernel
        medIA(s) = median(abs(dI(m,s)-dA(m,s)));    % identical-element kernel vs analytic AF x EEP
        medKA(s) = median(abs(dK(m,s)-dA(m,s)));    % embedded kernel vs analytic AF x EEP
    end
    clear dK dI dA
    fprintf('\nThree-way comparison, median |dB diff| over states (|E| > -25 dB, theta <= 80):\n');
    fprintf('  embedded vs identical-element : %.2f dB (theta0<=50: %.2f)\n',median(medKI,'omitnan'),median(medKI(lo),'omitnan'));
    fprintf('  identical-element vs AFxEEP   : %.2f dB (theta0<=50: %.2f)   <- checks the SWE machinery\n',median(medIA,'omitnan'),median(medIA(lo),'omitnan'));
    fprintf('  embedded vs AFxEEP            : %.2f dB (theta0<=50: %.2f)\n',median(medKA,'omitnan'),median(medKA(lo),'omitnan'));
    fprintf('Broadside peak embedded / identical-element: %.2f dB\n',20*log10(pkM(s0)/pkI(s0)));
    fprintf('Pointing error median: embedded %.2f deg, identical %.2f deg;  scan loss at theta0=60 median: embedded %.1f dB, identical %.1f dB\n', ...
            median(angErr),median(angErrI),median(lvl(th0==60)),median(lvlI(th0==60)));
    fprintf('Strongest off-beam lobe, max over states: embedded %.1f dB, identical %.1f dB\n',max(glLvl),max(glLvlI));

    % principal-plane cuts: embedded kernel vs identical-element kernel vs AF x EEP
    thS = [-fliplr(thg(2:end)), thg];
    figure('Name','Far-field cuts','Position',[40 40 1200 750]);
    for i = 1:nShow
        s = ss(i);  phc = mod(ph0(s),360);
        i1 = find(phg==phc,1);  i2 = find(phg==mod(phc+180,360),1);
        M3  = reshape(Mag(:,s), nTh,nPh);
        M3I = reshape(MagI(:,s),nTh,nPh);
        cutK = [fliplr(M3(2:end,i2).'),  M3(:,i1).'];
        cutI = [fliplr(M3I(2:end,i2).'), M3I(:,i1).'];
        uu = sind(thS(:))*cosd(phc);  vv = sind(thS(:))*sind(phc);
        AF  = abs(exp(1j*k*d*(uu*idxA(:,1).' + vv*idxA(:,2).'))*W(:,s));
        EEP = eepLookup(EEPint,thS(:),(phc-eepPhiOffset)*ones(numel(thS),1));
        AFE = AF.*EEP/(P*eep0); % 0 dB = broadside AF*EEP peak
        subplot(2,ceil(nShow/2),i); hold on; grid on;
        plot(thS,20*log10(max(cutK(:)/pkM(s0),1e-4)),'b','LineWidth',1.5);
        plot(thS,20*log10(max(cutI(:)/pkI(s0),1e-4)),'-.','Color',[0.85 0.33 0.10],'LineWidth',1.4);
        plot(thS,20*log10(max(AFE,1e-4)),'k--','LineWidth',1.1);
        xline(th0(s),':k'); xlim([-89 89]); ylim([-50 5]);
        xlabel(sprintf('\\theta [deg], cut \\phi = %g/%g',phc,mod(phc+180,360)));
        ylabel('|E| rel. to own broadside peak [dB]');
        title(sprintf('scan (%g,%g)',th0(s),ph0(s)));
        if i == 1, legend('embedded kernel','identical-element kernel','AF \times EEP (FF\_single)','commanded \theta_0','Location','south'); end
    end

    % (u,v) maps
    U = sind(TTg).*cosd(PPg);  V = sind(TTg).*sind(PPg);
    figure('Name','Far-field (u,v) maps','Position',[40 40 1100 900]);
    for i = 1:nShow
        s = ss(i);
        subplot(2,ceil(nShow/2),i);
        D = 20*log10(max(reshape(Mag(:,s),nTh,nPh)/pkM(s0),1e-4));
        surf(U,V,zeros(size(U)),D,'EdgeColor','none'); view(2); axis equal tight; caxis([-40 0]); colorbar; colormap("jet"); hold on;
        plot3(sind(th0(s))*cosd(ph0(s)),sind(th0(s))*sind(ph0(s)),10,'wx','MarkerSize',9,'LineWidth',1.5);
        xlabel('u = sin\theta cos\phi'); ylabel('v = sin\theta sin\phi'); title(sprintf('|E| [dB], scan (%g,%g)',th0(s),ph0(s)));
    end

    % scan performance over all scan states
    figure('Name','Scan performance','Position',[40 40 1500 450]);
    subplot(1,3,1); scatter(th0,angErr,24,mod(ph0,180),'filled'); grid on; colorbar;
    xlabel('commanded \theta_0 [deg]'); ylabel('angle(peak, commanded) [deg]'); title('pointing error (grid-limited)');
    subplot(1,3,2); scatter(th0,lvl,24,mod(ph0,180),'filled'); grid on; hold on; colorbar;
    plot(0:90,20*log10(max(cosd(0:90),1e-3)),'k--'); ylim([-30 3]);
    xlabel('commanded \theta_0 [deg]'); ylabel('main-beam peak rel. to broadside [dB]'); title('scan loss (dashed: cos\theta, field)');
    subplot(1,3,3); scatter(th0,glLvl,24,mod(ph0,180),'filled'); grid on; colorbar;
    xlabel('commanded \theta_0 [deg]'); ylabel('strongest lobe outside main beam [dB]'); title('sidelobe / grating-lobe level');

    % embedded vs identical-element kernel: scan metrics and kernel difference
    figure('Name','Embedded vs identical-element kernel','Position',[40 40 1500 800]);
    subplot(2,3,1); hold on; grid on;
    plot(th0,angErr,'bo',th0,angErrI,'x','Color',[0.85 0.33 0.10]);
    xlabel('\theta_0 [deg]'); ylabel('pointing error [deg]'); legend('embedded','identical','Location','best');
    subplot(2,3,2); hold on; grid on;
    plot(th0,lvl,'bo',th0,lvlI,'x','Color',[0.85 0.33 0.10]); plot(0:90,20*log10(max(cosd(0:90),1e-3)),'k--');
    ylim([-30 3]); xlabel('\theta_0 [deg]'); ylabel('main-beam peak rel. to broadside [dB]'); title('scan loss');
    subplot(2,3,3); hold on; grid on;
    plot(th0,glLvl,'bo',th0,glLvlI,'x','Color',[0.85 0.33 0.10]);
    xlabel('\theta_0 [deg]'); ylabel('strongest off-beam lobe [dB]'); title('sidelobe / grating lobe');
    subplot(2,3,4); scatter(th0,dKern,24,mod(ph0,180),'filled'); grid on; colorbar;
    xlabel('\theta_0 [deg]'); ylabel('||K_{emb}-K_{id}|| / ||K_{emb}||'); title('kernel difference per scan state');
    subplot(2,3,5); hold on; grid on;
    plot(th0,medKI,'o',th0,medIA,'s',th0,medKA,'^');
    xlabel('\theta_0 [deg]'); ylabel('median |dB diff|');
    legend('emb. vs identical','identical vs AF\timesEEP','emb. vs AF\timesEEP','Location','best'); title('pattern differences');
    subplot(2,3,6); semilogy(sv,'b-o'); hold on; semilogy(svI,'-s','Color',[0.85 0.33 0.10]); grid on;
    xlabel('index'); ylabel('\sigma_i'); legend('embedded','identical'); title('singular values');

    % near field: plane above the array and x-z cut (valid outside the source sphere r > Rarr)
    nfZ = 1.3*Rarr;  nfSpan = 2*Rarr;
    xs = linspace(-nfSpan,nfSpan,nfN);  zs = linspace(0,nfSpan,nfN/2);
    [XX,YY] = meshgrid(xs,xs);
    fprintf('Near field: plane z = %.0f mm and x-z cut ... ',nfZ); tic
    Mpl = nfMag([XX(:),YY(:),nfZ*ones(numel(XX),1)],Kt(:,ss),Nk,k,c,chunk);
    [XZ,ZZ] = meshgrid(xs,zs);
    Mcut = nfMag([XZ(:),zeros(numel(XZ),1),ZZ(:)],Kt(:,ss),Nk,k,c,chunk);
    Mcut(vecnorm([XZ(:),ZZ(:)],2,2) < 1.05*Rarr,:) = NaN;    % inside the source sphere the SWE is not valid
    fprintf('%.0f s\n',toc);
    figure('Name','Near-field reconstruction','Position',[40 40 1300 650]);
    for i = 1:nShow
        s = ss(i);
        subplot(2,nShow,i);
        A1 = reshape(Mpl(:,i),nfN,nfN);
        imagesc(xs,xs,20*log10(max(A1/max(A1(:)),1e-4))); axis xy equal tight; caxis([-60 0]); colorbar; colormap("jet");
        title(sprintf('|E| on z = %.0f mm, scan (%g,%g)',nfZ,th0(s),ph0(s))); xlabel('x [mm]'); ylabel('y [mm]');
        subplot(2,nShow,nShow+i);
        A2 = reshape(Mcut(:,i),nfN/2,nfN);
        imagesc(xs,zs,20*log10(max(A2/max(A2(:)),1e-4)),'AlphaData',~isnan(A2)); axis xy equal tight; caxis([-60 0]); colorbar; colormap("jet");
        title(sprintf('|E| in y = 0 plane, scan (%g,%g)',th0(s),ph0(s))); xlabel('x [mm]'); ylabel('z [mm]');
    end
end

%% LOCAL FUNCTIONS
function w = nDegVec(N)
% spherical-wave degree n of every mode j = 1..2N(N+2) (odd j: TE, even j: TM), as in the Delta-T diagnostic
    J = 2*N*(N+2);  pp = (1:J).';  sM = 2-mod(pp,2);
    w = floor(sqrt((pp-sM)/2+1));
end

function Q = fitW(A,E,lambda,wj)
% ridge fit with a per-mode penalty weight wj (J x 1): minimise ||A q - E||^2 + (lambda*normest)^2 * ||diag(wj) q||^2
% (columns of A are normalised first; wj = ones)
    J  = size(A,2);
    sc = 1./max(vecnorm(A,2,1),realmin);
    As = A.*sc;
    x  = [As; lambda*normest(As,1e-2)*diag(wj)] \ [E; zeros(J,size(E,2))];
    Q  = x.*sc.';
end

function G = eepLookup(F,th,ph)
% Single-element EEP magnitude. th signed [deg] (negative = other side of the cut), ph [deg].
% Maps any direction onto the CST file convention (theta signed, phi in [-90,90]).
    neg = th < 0;
    th  = abs(th);  ph = ph + 180*neg;
    ph  = mod(ph+180,360)-180;                          % [-180,180)
    fl  = abs(ph) > 90;
    th(fl) = -th(fl);  ph(fl) = ph(fl) - 180*sign(ph(fl));
    G = F(th,ph);
end

function [Er,Et,Ep] = evalSWE(Nk,k,c,r,th,ph,Ksel,chunk)
% Spherical-wave field components (r [m], th, ph [rad], column vectors) for the coefficient columns Ksel, in chunks.
    n = numel(r);  nS = size(Ksel,2);
    Er = zeros(n,nS);  Et = Er;  Ep = Er;
    Er = complex(Er);  Et = complex(Et);  Ep = complex(Ep);
    for i0 = 1:chunk:n
        ii = i0:min(i0+chunk-1,n);
        [Fr,Ft,Fp] = swfModes(Nk,k,r(ii),th(ii),ph(ii),c);
        Er(ii,:) = Fr*Ksel;  Et(ii,:) = Ft*Ksel;  Ep(ii,:) = Fp*Ksel;
    end
end

function M = nfMag(Pmm,Ksel,Nk,k,c,chunk)
% |E| at points Pmm [mm, relative to the array centre] for the coefficient columns Ksel.
    rr = vecnorm(Pmm,2,2);
    [Er,Et,Ep] = evalSWE(Nk,k,c,rr*1e-3,acos(Pmm(:,3)./rr),atan2(Pmm(:,2),Pmm(:,1)),Ksel,chunk);
    M = sqrt(abs(Er).^2+abs(Et).^2+abs(Ep).^2);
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

function ii = idx3(m,K)
    f  = find(m);
    ii = [f; f+K; f+2*K];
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

function Q = fitMulti(A,E,lambda)
    J  = size(A,2);
    sc = 1./max(vecnorm(A,2,1),realmin);
    As = A.*sc;
    x  = [As; lambda*normest(As,1e-2)*eye(J)] \ [E; zeros(J,size(E,2))];
    Q  = x.*sc.';
end

function e = relL2c(Ef,Eg)
    e = norm(Ef-Eg)/max(norm(Eg),realmin);
end

function e = relL2abs(Ef,Eg,K)
    a = sqrt(abs(Ef(1:K)).^2+abs(Ef(K+1:2*K)).^2+abs(Ef(2*K+1:end)).^2);
    b = sqrt(abs(Eg(1:K)).^2+abs(Eg(K+1:2*K)).^2+abs(Eg(2*K+1:end)).^2);
    e = norm(a-b)/max(norm(b),realmin);
end