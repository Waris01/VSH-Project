% GP refinement of the 16x16 array kernel from measured near-field scans.
%
% Builds the embedded element library (element-centred SWEs, order Nel, fitted to the
% 4x4 single-element near fields) and compares it with the measured near field (Ex, Ey
% on a planar scan at zProbe) of several steered states of the 16x16 array. A frame
% search (8 signed axis permutations x conj x azimuth sign x elevation sign) fixes the
% scan-to-array geometry. For each state a pointing offset (du,dv) is fitted first,
% then a Gaussian process models the per-element excitation errors eps (amplitude and
% phase) on top of the nominal plane-wave weights, with a spatial and a scan-dependent
% covariance term. Hyper-parameters are chosen by leave-one-state-out cross-validation
% (grid) and checked by 1D/2D sweeps of the held-out near-field MSE (eq. 33). The
% calibrated excitation is validated in the near field and in the far field (NF->FF of
% the scan vs. direct sum of element SWEs), and predicted eps / pointing offsets are
% evaluated on the full scan grid, optionally as an array-SWE kernel Kc = Tt*(W.*(1+eps)).
%
% Data:      folder  = scan files, e.g. 'Scanning/NFH_255_X_m10_0.mat' and '..._Y_...'
%                      (S21, X, Y, frequencies; X/Y pairs per state, serpentine order)
%            folder4 = 4x4 single-element exports, e.g. 'Broadside 4by4/NF_p12.txt'
% Settings:  measurement: fMeas, folder, zProbe, yOff, dataSet, geoOverride
%            library/array: Nx, d, folder4, firstIsX, org4, interiorMode, Nel, pFit,
%            lamB, cacheFile, rebuildLib
%            GP: hp0 (s0, rho, lx, s1, lu, lpsi, noiseRel, mode), doGrid, nIt,
%            usePointing, ptRange, ptStep, lpPt, lamPt, rff
%            sweep: doSweep, do2D, adoptBest
%            kernel output: buildKc, lambda, NkMargin, rPatch, sphereSafety, chunk
% Produces:  figures: hyper-parameter sweeps (1D, 2D), MSE / excitation error / pointing
%            vs. scan angle, excitation errors per element (amplitude, phase, ratio in
%            dB, element x state), far-field cuts per state (measured | nominal |
%            + pointing | + GP in-sample | + GP held-out), near-field top views
%            (measured | theory | GP | deviations); with buildKc: kernel before/after
%            GP, kernel change per scan state, far-field (u,v) maps
%            files: GP_vs_theory_table.csv, GP_vs_theory_table.tex, kernelGP_result.mat
%            (epsAll, epsFit, hp, alpha, du0, dv0, and Kc, Kt, Tt, Nk if buildKc),
%            elementLib_cache.mat, Tt_cache.mat
%            console: frame-search ranking, fitted pointing offsets, CV residuals,
%            sweep result, in-sample residuals, excitation error rms, phase error table,
%            GP hyper-parameters, NF errors per state, kernel change
% Needs:     evalSWE, swfModes
% Notes:     The cache files are checked against fMeas, Nel and Nx only; set
%            rebuildLib = true after changing other library settings. The frame is
%            chosen automatically on the eps = 0 residual unless geoOverride is set.
%            Pointing offsets are fitted with eps = 0 and absorb part of what the GP
%            could otherwise explain; held-out numbers predict both offset and eps of
%            the left-out state from the other states, so they need S >= 2. The GP
%            hyper-parameters are fixed over scan angle and chosen on the same data
%            that the sweep evaluates, so the reported MSE is optimistic. The measured
%            far field is a plain DFT of the scan plane without probe correction. The
%            element library functions are copied from the 16x16 kernel script; the
%            c parameter of swfModes selects the radial function (h_n^(2)), not the
%            speed of light.
% Related:   TheoryKernel16x16_4x4lib_elem_v2, KernelTheory, NearFieldSWE

clear; clc; close all;

%% SETTINGS: measurement
fMeas   = 15.5e9;                 % measurement band is 15.4-15.7 GHz 
folder  = 'Scanning';
zProbe  = 60;  yOff = 19;         % [mm] probe distance, array-centre offset in scan y
dataSet = { 'H',0,0; 'H',-10,0; 'H',-20,0; 'H',-30,0; ...
    'H',0,-10; 'H',0,-20; 'H',0,-30; 'H',30,30 }; % complete X/Y pairs {pol, az, el}; add 'H',0,0 and all others you have
geoOverride = [];                 % [] -> automatic frame search; else [iGeo conj azSign elSign]

%% SETTINGS: element library / array (same meaning as in the kernel script)
c0 = 299792458;  k = 2*pi*fMeas/c0;
c  = 4; % swfModes radial function: h_n^(2), outgoing for e^{+jwt} 
Nx = 16;  d = 11e-3;  dmm = 1e3*d;
folder4 = 'Broadside 4by4';  firstIsX = true;
org4 = [1.5*dmm 1.5*dmm 0.133];  % mm
interiorMode = 'half';
Nel = 6;  pFit = 4;  lamB = 1e-3;
cacheFile = 'elementLib_cache.mat';  rebuildLib = false;

%% SETTINGS: GP
hp0 = struct('mode','angle','s0',0.15,'rho',0.5,'lx',30,'s1',0.05,'lu',0.3,'lpsi',1.0,'noiseRel',0.05);
doGrid = true;  nIt = 3;
usePointing = true;               % fit a per-state pointing offset (du,dv) before the GP (separates pointing error from element errors)
ptRange = 0.15;  ptStep = 0.015;  % grid-search range / step in (u,v), then fminsearch refinement
lpPt = 0.3;  lamPt = 1e-2;        % offset interpolation over (u,v): SE length scale, ridge (offset shrinks to 0 away from measured states)
rff = 50;  rffmm = rff*1e3;

%% SETTINGS: optional array-SWE kernel output
buildKc = false;  lambda = 1e-6;  NkMargin = 6;  rPatch = 6;  sphereSafety = 1.1;  chunk = 500;
[TH,PH] = ndgrid(10:5:90,0:5:360);  th0 = [0;TH(:)];  ph0 = [0;PH(:)];       % scan grid for the output kernel

%% GEOMETRY AND ELEMENT LIBRARY
P = Nx^2;
[IX,IY] = ndgrid(0:Nx-1,0:Nx-1);  idxA = [IX(:),IY(:)];
off = (idxA-(Nx-1)/2)*dmm;                                   % element centres rel. to array centre [mm]
if isfile(cacheFile) && ~rebuildLib
    Lc = load(cacheFile);
    if abs(Lc.fMeas-fMeas) > 1 || Lc.Nel ~= Nel || Lc.Nx ~= Nx, error('Cache does not match settings: set rebuildLib = true'); end
    Qel = Lc.Qel;  dLibMin = Lc.dLibMin;
else
    cfg = struct('Nx',Nx,'dmm',dmm,'folder4',folder4,'firstIsX',firstIsX,'org4',org4,'interiorMode',interiorMode, 'Nel',Nel,'pFit',pFit,'lamB',lamB,'k',k,'c',c);
    [Qel,dLibMin] = buildElementLib(cfg);
    save(cacheFile,'Qel','dLibMin','fMeas','Nel','Nx','-v7.3');
end
fprintf('Element library ready: %d elements, Nel = %d, closest library point %.1f mm\n',P,Nel,dLibMin);

%% LOAD MEASUREMENTS
S = size(dataSet,1);  Exs = cell(S,1);  Eys = cell(S,1);  azc = zeros(S,1);  elc = zeros(S,1);
for s = 1:S
    [Exs{s},Eys{s},x,y] = loadPair(folder,dataSet{s,1},dataSet{s,2},dataSet{s,3},fMeas);
    azc(s) = dataSet{s,2};  elc(s) = dataSet{s,3};
end
[XX,YY] = meshgrid(x,y-yOff);  Np = numel(XX);

%% FRAME / SIGN SEARCH (eps = 0): 8 signed permutations x conj x azimuth sign x elevation sign
geoList = {};
for sw = 0:1, for sx = [1 -1], for sy = [1 -1]
    M = diag([sx sy]); if sw, M = M*[0 1;1 0]; end
    geoList{end+1} = M; %#ok<SAGROW>
end, end, end
nG = numel(geoList);  Gst = cell(nG,1);  resT = nan(nG,2,2,2);
for g = 1:nG
    pa = geoList{g}*[XX(:).'; YY(:).'];
    Gst{g} = buildG([pa.', zProbe*ones(Np,1)],off,Qel,Nel,k,c);
    for cj = 0:1
        Mm = stackData(geoList{g},Exs,Eys,cj);
        for ia = 1:2, for ie = 1:2
            [U,V] = steer(azc,elc,3-2*ia,3-2*ie);
            W = exp(-1j*k*d*(idxA(:,1)*U.'+idxA(:,2)*V.'));
            r = zeros(S,1);  for s = 1:S, r(s) = relres(Gst{g},Mm(:,s),W(:,s)); end
            resT(g,cj+1,ia,ie) = mean(r);
        end, end
    end
end
[~,ord] = sort(resT(:));
fprintf('Frame search, mean relative NF residual with eps = 0 (best 6):\n');
for i = 1:6
    [g,cj,ia,ie] = ind2sub(size(resT),ord(i));
    fprintf('  geo %d  conj %d  azSign %+d  elSign %+d : %.3f\n',g,cj-1,3-2*ia,3-2*ie,resT(ord(i)));
end
if isempty(geoOverride), [g,cj,ia,ie] = ind2sub(size(resT),ord(1)); cj = cj-1; azS = 3-2*ia; elS = 3-2*ie;
else, g = geoOverride(1); cj = geoOverride(2); azS = geoOverride(3); elS = geoOverride(4); end
fprintf('Using geo %d (M = [%d %d; %d %d]), conj %d, azSign %+d, elSign %+d\n',g,geoList{g}',cj,azS,elS);
G  = Gst{g};  Mm = stackData(geoList{g},Exs,Eys,cj);  clear Gst
pa = geoList{g}*[XX(:).'; YY(:).'];  xa = pa(1,:).';  ya = pa(2,:).';
[U,V] = steer(azc,elc,azS,elS);
Wc = exp(-1j*k*d*(idxA(:,1)*U.'+idxA(:,2)*V.'));              % commanded steering
dU = zeros(S,1);  dV = dU;
if usePointing, [dU,dV] = fitPointing(G,Mm,U,V,k,d,idxA,ptRange,ptStep); end
Wm = exp(-1j*k*d*(idxA(:,1)*(U+dU).'+idxA(:,2)*(V+dV).'));    % steering actually seen by the data
if usePointing
    fprintf('\nPointing offsets per state (fitted with eps = 0, kernel-frame u,v):\n');
    for s = 1:S
        ua = U(s)+dU(s);  va = V(s)+dV(s);
        %elA = elS*asind(va);  azA = azS*asind(max(-1,min(1,ua/cosd(asind(va)))));
        elA = elS*asind(va);  azA = azS*asind(max(-1,min(1,ua)));
        fprintf('  cmd (%g,%g): du %+.3f dv %+.3f -> actual (az,el) = (%.1f,%.1f) deg | NF residual %.3f -> %.3f\n', ...
            azc(s),elc(s),dU(s),dV(s),azA,elA,relres(G,Mm(:,s),Wc(:,s)),relres(G,Mm(:,s),Wm(:,s)));
    end
end
hp = hp0;

%% HYPER-PARAMETERS BY LEAVE-ONE-STATE-OUT CV
if S >= 2
    if doGrid
        best = inf;
        for s0 = [0.02 0.05 0.1 0.2 0.4], for nz = [0.05 0.1 0.2 0.3], for s1 = [0 0.05 0.1 0.2 0.3]
            h = hp0; h.s0 = s0; h.noiseRel = nz; h.s1 = s1;
            rc = cvRun(G,Mm,Wc,Wm,U,V,dU,dV,h,off,k,d,idxA,nIt,lpPt,lamPt);
            if mean(rc) < best, best = mean(rc); hp = h; end
        end, end, end
    end
    [rc,rn,rp,epsHold,WHold] = cvRun(G,Mm,Wc,Wm,U,V,dU,dV,hp,off,k,d,idxA,nIt,lpPt,lamPt);
    fprintf('\nCV (held-out state, NF residual): nominal %s | + predicted pointing %s | + pointing + GP %s\n',mat2str(rn,3),mat2str(rp,3),mat2str(rc,3));
    fprintf('hp: s0 %.2f rho %.2f lx %.0f s1 %.2f lu %.2f lpsi %.2f noise %.2f (%s)\n',hp.s0,hp.rho,hp.lx,hp.s1,hp.lu,hp.lpsi,hp.noiseRel,hp.mode);
else
    epsHold = zeros(P,1);  WHold = Wm;  warning('Only one state: no cross-validation possible.');
end

%% HYPER-PARAMETER SWEEP, metric = held-out near-field MSE, mean over the leave-one-state-out folds
doSweep = true;  do2D = true;  adoptBest = false;     % adoptBest: replace hp by the best point found in the sweep
if doSweep && S >= 2
    cvm  = @(h) cvMSE(G,Mm,Wc,Wm,U,V,dU,dV,h,off,k,d,idxA,nIt,lpPt,lamPt);
    mseRef = cvm(hp);  bestM = mseRef;  hpBest = hp;
    fprintf('\nSweep reference: chosen hp gives held-out MSE = %.2f dB\n',mseRef);
    fac = [0.25 0.5 0.7 1 1.4 2 4];

    % 1D sweeps: one parameter at a time, others fixed at the chosen values
    names = {'s0','rho','lx','s1','noiseRel'};
    if strcmp(hp.mode,'angle'), names{end+1} = 'lu'; else, names{end+1} = 'lpsi'; end
    nN = numel(names);  vals = cell(nN,1);  mse1 = cell(nN,1);
    figure('Name','Hyper-parameter sweep (1D)','Position',[50 50 1300 700]);
    for i = 1:nN
        nm = names{i};
        switch nm
            case 'rho', v = unique([0 0.1 0.25 0.5 0.75 0.9 1 hp.rho]);
            case 's1',  v = unique([0 0.02 0.05 0.1 0.2 0.3 hp.s1]);
            otherwise,  v = unique(hp.(nm)*fac);
        end
        m1 = zeros(size(v));
        for j = 1:numel(v)
            h = hp;  h.(nm) = v(j);
            m1(j) = cvm(h);
            if m1(j) < bestM, bestM = m1(j);  hpBest = h; end
        end
        vals{i} = v;  mse1{i} = m1;
        subplot(2,3,i); hold on; grid on;
        if any(strcmp(nm,{'rho','s1'})), plot(v,m1,'bo-','LineWidth',1.3);
        else, semilogx(v,m1,'bo-','LineWidth',1.3); end
        plot(hp.(nm),mseRef,'rp','MarkerSize',12,'MarkerFaceColor','r');
        [mn,jm] = min(m1);  plot(v(jm),mn,'gs','MarkerSize',10,'LineWidth',1.5);
        xlabel(nm); ylabel('held-out MSE^{(dB)} [dB]');
        title(sprintf('%s: chosen %.3g, best %.3g (%.2f dB better)',nm,hp.(nm),v(jm),mseRef-mn),'FontSize',8);
        if i == 1, legend({'sweep','chosen','min'},'Location','best'); end
        fprintf('  %-8s chosen %-8.3g -> %.2f dB | best in sweep %-8.3g -> %.2f dB\n',nm,hp.(nm),mseRef,v(jm),mn);
    end

    % 2D maps: (s0 x noiseRel) and (s0 x s1), third parameter at chosen value
    if do2D
        s0v = hp.s0*fac;  nzv = hp.noiseRel*fac;  s1v = unique([0 0.02 0.05 0.1 0.2 0.3 hp.s1]);
        M1 = zeros(numel(nzv),numel(s0v));  M2 = zeros(numel(s1v),numel(s0v));
        for a = 1:numel(s0v)
            for b = 1:numel(nzv)
                h = hp;  h.s0 = s0v(a);  h.noiseRel = nzv(b);
                M1(b,a) = cvm(h);
                if M1(b,a) < bestM, bestM = M1(b,a);  hpBest = h; end
            end
            for b = 1:numel(s1v)
                h = hp;  h.s0 = s0v(a);  h.s1 = s1v(b);
                M2(b,a) = cvm(h);
                if M2(b,a) < bestM, bestM = M2(b,a);  hpBest = h; end
            end
        end
        figure('Name','Hyper-parameter sweep (2D)','Position',[60 60 1200 480]);
        subplot(1,2,1); imagesc(M1); axis xy; colorbar; hold on;
        set(gca,'XTick',1:numel(s0v),'XTickLabel',compose('%.3g',s0v),'YTick',1:numel(nzv),'YTickLabel',compose('%.3g',nzv));
        [~,ij] = min(M1(:)); [bb,aa] = ind2sub(size(M1),ij);  plot(aa,bb,'w*','MarkerSize',12,'LineWidth',1.5);
        plot(find(abs(s0v-hp.s0)<eps(hp.s0)*4,1),find(abs(nzv-hp.noiseRel)<eps(hp.noiseRel)*4,1),'ko','MarkerSize',10,'LineWidth',1.5);
        xlabel('s0'); ylabel('noiseRel'); title('held-out MSE [dB]  (o chosen, * min)');
        subplot(1,2,2); imagesc(M2); axis xy; colorbar; hold on;
        set(gca,'XTick',1:numel(s0v),'XTickLabel',compose('%.3g',s0v),'YTick',1:numel(s1v),'YTickLabel',compose('%.3g',s1v));
        [~,ij] = min(M2(:)); [bb,aa] = ind2sub(size(M2),ij);  plot(aa,bb,'w*','MarkerSize',12,'LineWidth',1.5);
        plot(find(abs(s0v-hp.s0)<eps(hp.s0)*4,1),find(abs(s1v-hp.s1)<1e-12,1),'ko','MarkerSize',10,'LineWidth',1.5);
        xlabel('s0'); ylabel('s1'); title('held-out MSE [dB]  (o chosen, * min)');
    end

    fprintf('Sweep result: chosen hp %.2f dB | best point found %.2f dB (s0 %.3g rho %.3g lx %.3g s1 %.3g lu %.3g noise %.3g)\n', ...
        mseRef,bestM,hpBest.s0,hpBest.rho,hpBest.lx,hpBest.s1,hpBest.lu,hpBest.noiseRel);
    if bestM > mseRef - 0.1, fprintf('  -> chosen parameters are within 0.1 dB of the best sweep point (a flat optimum).\n'); end
    if adoptBest && bestM < mseRef - 0.05
        hp = hpBest;  fprintf('  -> adopting best sweep point as hp.\n');
        [rc,rn,rp,epsHold,WHold] = cvRun(G,Mm,Wc,Wm,U,V,dU,dV,hp,off,k,d,idxA,nIt,lpPt,lamPt);
    end
end

%% FINAL FIT ON ALL STATES
ptsFit = mkPts(off,U,V,k,d,idxA);
[eFit,zFit,alpha] = gpFit(G,Mm,Wm,ptsFit,hp,nIt);
epsFit = reshape(eFit,P,S);
for s = 1:S
    fprintf('state (%g,%g): NF residual nominal %.3f -> +pointing %.3f -> +GP (in-sample) %.3f\n',azc(s),elc(s), ...
        relres(G,Mm(:,s),Wc(:,s)),relres(G,Mm(:,s),Wm(:,s)),relres(G,Mm(:,s),Wm(:,s).*(1+epsFit(:,s))));
end
ee = 1+epsFit;  ee = ee./mean(ee,1);
fprintf('Excitation error (common factor removed): amplitude rms %.2f dB, phase rms %.1f deg\n', rms(20*log10(abs(ee(:)))),rms(angle(ee(:)))*180/pi);

%% PHASE ERROR OF THE RECONSTRUCTION (amplitude-weighted rms within -20 dB of the peak)
phErr = nan(S,2);                                   % [theory, pointing + GP in-sample] in deg
for s = 1:S
    m   = Mm(:,s);
    gN  = G*Wc(:,s);                    gN = gN*((gN'*m)/(gN'*gN));      % best complex scale (same as the fit)
    gC  = G*(Wm(:,s).*(1+epsFit(:,s))); gC = gC*((gC'*m)/(gC'*gC));
    mag = abs(m(1:Np)).^2 + abs(m(Np+1:end)).^2;
    msk = mag > 10^(-20/10)*max(mag);               % -20 dB power mask
    wgt = mag(msk)/sum(mag(msk));
    for j = 1:2
        g  = {gN,gC};  g = g{j};
        pe = angle(g(1:Np).*conj(m(1:Np)) + g(Np+1:end).*conj(m(Np+1:end)));   % phase of the 2-component vector
        pe = pe(msk);
        phErr(s,j) = sqrt(sum(wgt.*pe.^2))*180/pi;
    end
end
stateNamePh = arrayfun(@(s) sprintf('(%g,%g)',azc(s),elc(s)),(1:S).','UniformOutput',false);
disp(table(stateNamePh,phErr(:,1),phErr(:,2),'VariableNames',{'state','phase_err_theory_deg','phase_err_GP_deg'}));

%% SCAN-ANGLE PARAMETRISATION: MSE (eq. 33), GP parameters vs scan angle, theory-vs-GP table
elCut  = 0;  azCut = (-70:1:70).';          % 1D cut for the continuous GP-prediction curves
ncomp  = 2;                                 % measured components (Ex,Ey); set 3 if Ez is ever included

% MSE^(dB) = 10 log10( ||Erec - Egt||^2 / (ncomp*K*Pref) ),  Pref = max_k |E_gt|^2
% Erec is scaled by the best complex scalar alpha (unknown VNA reference), as in the fit itself
mseF = @(g,m) 10*log10( norm(g*((g'*m)/(g'*g)) - m)^2 / ...
    (ncomp*Np*max(abs(m(1:Np)).^2 + abs(m(Np+1:end)).^2)) );
dirv = @(u,v) [u(:) v(:) sqrt(max(1-u(:).^2-v(:).^2,0))];
angB = @(a,b) acosd(max(-1,min(1,sum(a.*b,2))));
nrmE = @(e) (1+e)./mean(1+e,1);             % common factor removed (same as 'ee' above)

% per measured state
mseT = nan(S,4);                            % [theory, +pointing, +pointing+GP in-sample, +pointing+GP held-out]
for s = 1:S
    m  = Mm(:,s);
    wv = {Wc(:,s), Wm(:,s), Wm(:,s).*(1+epsFit(:,s)), WHold(:,s).*(1+epsHold(:,s))};
    for j = 1:4, mseT(s,j) = mseF(G*wv{j},m); end
end
if S < 2, mseT(:,4) = NaN; end

eeF = nrmE(epsFit);   ampF = rms(20*log10(abs(eeF)),1).';  phF = rms(angle(eeF),1).'*180/pi;
eeH = nrmE(epsHold);  ampH = rms(20*log10(abs(eeH)),1).';  phH = rms(angle(eeH),1).'*180/pi;
if S < 2, ampH(:) = NaN;  phH(:) = NaN; end

sgn = sign(azc);  sgn(sgn==0) = 1;
thS   = sgn.*asind(hypot(U,V));                              % signed commanded scan angle from broadside [deg]
ptErr = angB(dirv(U,V),dirv(U+dU,V+dV));                     % fitted pointing error [deg]
[thSort,io] = sort(thS);

% continuous GP prediction along the cut (static + scan-dependent part), no data needed
[uC,vC] = steer(azCut,elCut*ones(size(azCut)),azS,elS);
nC = numel(azCut);  ampC = zeros(nC,1);  phC = ampC;
for ii = 1:nC
    e1 = gpCov(mkPts(off,uC(ii),vC(ii),k,d,idxA),ptsFit,hp)*zFit;
    e1 = (1+e1)/mean(1+e1);
    ampC(ii) = rms(20*log10(abs(e1)));  phC(ii) = rms(angle(e1))*180/pi;
end
[duC,dvC] = predictPointing(U,V,dU,dV,uC,vC,lpPt,lamPt);
ptC   = angB(dirv(uC,vC),dirv(uC+duC,vC+dvC));
thCut = sign(azCut).*asind(hypot(uC,vC));

% figure: MSE and GP parameters vs scan angle
figure('Name','Parametrisation vs scan angle','Position',[60 60 1200 800]);
subplot(2,2,1); hold on; grid on;
mk2 = {'bs--','g^:','ro-','md-.'};
lab2 = {'theory (nominal)','+ pointing','+ pointing + GP (in-sample)','+ pointing + GP (held-out)'};
for j = 1:4, plot(thSort,mseT(io,j),mk2{j},'LineWidth',1.3); end
xlabel('scan angle \theta_0 [deg] (signed)'); ylabel('MSE^{(dB)} [dB]'); title('near-field MSE, eq. (33)');
legend(lab2,'Location','best');

subplot(2,2,2); hold on; grid on;
plot(thCut,ampC,'r-','LineWidth',1.3);
plot(thS,ampF,'ro','MarkerFaceColor','r'); plot(thS,ampH,'md','LineWidth',1.2);
xlabel('scan angle \theta_0 [deg] (signed)'); ylabel('rms |\epsilon| [dB]'); title('excitation error: amplitude');
legend({sprintf('GP prediction (el = %g cut)',elCut),'fitted (in-sample)','held-out'},'Location','best');

subplot(2,2,3); hold on; grid on;
plot(thCut,phC,'r-','LineWidth',1.3);
plot(thS,phF,'ro','MarkerFaceColor','r'); plot(thS,phH,'md','LineWidth',1.2);
xlabel('scan angle \theta_0 [deg] (signed)'); ylabel('rms \angle\epsilon [deg]'); title('excitation error: phase');

subplot(2,2,4); hold on; grid on;
plot(thCut,ptC,'r-','LineWidth',1.3); plot(thS,ptErr,'ro','MarkerFaceColor','r');
xlabel('scan angle \theta_0 [deg] (signed)'); ylabel('pointing error \delta [deg]'); title('pointing offset (fitted / interpolated)');
legend({'kernel-ridge prediction','fitted'},'Location','best');

% table: theoretical kernel (du = dv = 0, eps = 0) vs GP kernel, per measured state
stateName = arrayfun(@(s) sprintf('(%g,%g)',azc(s),elc(s)),(1:S).','UniformOutput',false);
T = table(stateName,thS,mseT(:,1),mseT(:,2),mseT(:,3),mseT(:,4),dU,dV,ptErr,ampF,phF, ...
    'VariableNames',{'state','theta0_deg','MSE_theory','MSE_pointing','MSE_GP_in','MSE_GP_heldout', 'du','dv','pointErr_deg','epsAmp_rms_dB','epsPhase_rms_deg'});
disp(T);  writetable(T,'GP_vs_theory_table.csv');
Th = table(hp.s0,hp.rho,hp.lx,hp.s1,hp.lu,hp.lpsi,hp.noiseRel,'VariableNames', {'s0','rho','lx_mm','s1','lu','lpsi','noiseRel'});
fprintf('GP hyper-parameters (fixed over scan angle, mode = %s):\n',hp.mode);  disp(Th);

fid = fopen('GP_vs_theory_table.tex','w');                    % LaTeX version for the report
fprintf(fid,'\\begin{tabular}{lrrrrrrr}\n\\hline\n');
fprintf(fid,'state & $\\theta_0$ [deg] & MSE theory [dB] & MSE GP in [dB] & MSE GP cv [dB] & $\\delta$ [deg] & $|\\varepsilon|$ rms [dB] & $\\angle\\varepsilon$ rms [deg] \\\\\n\\hline\n');
for s = 1:S
    fprintf(fid,'%s & %.1f & %.1f & %.1f & %.1f & %.2f & %.2f & %.1f \\\\\n',stateName{s},thS(s), mseT(s,1),mseT(s,3),mseT(s,4),ptErr(s),ampF(s),phF(s));
end
fprintf(fid,'\\hline\n\\end{tabular}\n');  fclose(fid);

%% FIGURES: excitation errors per element
nShow = min(S,3);  figure('Name','Excitation errors','Position',[40 40 1300 600]);
for i = 1:nShow
    a = reshape(20*log10(abs(ee(:,i))),Nx,Nx).';  ph = reshape(angle(ee(:,i))*180/pi,Nx,Nx).';
    subplot(2,nShow,i);        imagesc(a);  axis xy equal tight; colorbar; title(sprintf('amp [dB], (%g,%g)',azc(i),elc(i)));
    subplot(2,nShow,nShow+i);  imagesc(ph); axis xy equal tight; colorbar; title('phase [deg]');
end

%% (B) EXCITATION-ERROR RATIO PLOTS PER ELEMENT, all states, in dB (ratio of fitted to nominal drive, common factor removed)
ampdB = 20*log10(abs(ee));  phdeg = angle(ee)*180/pi;           % ee = (1+eps)/mean(1+eps), P x S
aLim = max(1,ceil(max(abs(ampdB(:)))));  pLim = max(5,ceil(max(abs(phdeg(:)))/5)*5);
figure('Name','Excitation error ratio per element (dB)','Position',[20 20 260*S 560]);
tl = tiledlayout(2,S,'TileSpacing','compact','Padding','compact');
for s = 1:S
    nexttile(s);      imagesc(reshape(ampdB(:,s),Nx,Nx).');  axis xy equal tight; caxis([-aLim aLim]); colormap(gca,divMap(256));
    title(sprintf('(%g,%g)',azc(s),elc(s)),'FontSize',9);  if s == 1, ylabel('amp ratio [dB]'); end
    nexttile(S+s);    imagesc(reshape(phdeg(:,s),Nx,Nx).');  axis xy equal tight; caxis([-pLim pLim]); colormap(gca,divMap(256));
    xlabel('element ix');  if s == 1, ylabel('phase [deg]'); end
end
cb1 = colorbar(nexttile(S),'eastoutside');    cb1.Label.String = '20log_{10}|1+\epsilon| [dB]';
cb2 = colorbar(nexttile(2*S),'eastoutside');  cb2.Label.String = '\angle(1+\epsilon) [deg]';
title(tl,'Fitted excitation error ratio (1+\epsilon) per element, common factor removed');

% element-wise summary: amplitude ratio [dB] of every element for every state (rows = elements)
figure('Name','Excitation error ratio, element x state','Position',[40 40 900 500]);
subplot(1,2,1); imagesc(ampdB); colorbar; caxis([-aLim aLim]); colormap(gca,divMap(256));
xlabel('state'); ylabel('element index'); title('amplitude ratio [dB]');
set(gca,'XTick',1:S,'XTickLabel',arrayfun(@(s) sprintf('(%g,%g)',azc(s),elc(s)),1:S,'UniformOutput',false),'XTickLabelRotation',45);
subplot(1,2,2); imagesc(phdeg); colorbar; caxis([-pLim pLim]); colormap(gca,divMap(256));
xlabel('state'); ylabel('element index'); title('phase [deg]');
set(gca,'XTick',1:S,'XTickLabel',arrayfun(@(s) sprintf('(%g,%g)',azc(s),elc(s)),1:S,'UniformOutput',false),'XTickLabelRotation',45);

%% FAR-FIELD VALIDATION (measured: DFT of the NF plane, no probe correction; model: direct sum of element SWEs)
elv = (-80:0.5:80).';
for s = 1:S
    figure('Name',sprintf('FF cuts (%g,%g)',azc(s),elc(s)),'Position',[40 40 1100 420]);
    if S >= 2, Wh = WHold(:,s).*(1+epsHold(:,s)); else, Wh = Wm(:,s).*(1+epsFit(:,s)); end
    Wset = [Wc(:,s), Wm(:,s), Wm(:,s).*(1+epsFit(:,s)), Wh];
    for cutType = 1:2
        if cutType == 1, azq = azc(s)*ones(size(elv));  elq = elv;  xl = 'elevation [deg]'; ttl = sprintf('az = %g cut',azc(s));
        else,            azq = elv;  elq = elc(s)*ones(size(elv));  xl = 'azimuth [deg]';  ttl = sprintf('el = %g cut',elc(s)); end
        [uq,vq] = steer(azq,elq,azS,elS);  wq = sqrt(max(1-uq.^2-vq.^2,0));
        th = max(acos(wq),0.1*pi/180);  ph = atan2(vq,uq);
        curves = zeros(numel(elv),5);
        curves(:,1) = ffFromNF(Mm(1:Np,s),Mm(Np+1:end,s),xa,ya,k,uq,vq,th,ph);
        [Eth,Eph] = ffElements(Qel,off,Nel,k,c,th,ph,rffmm);
        curves(:,2:5) = sqrt(abs(Eth*Wset).^2 + abs(Eph*Wset).^2);
        subplot(1,2,cutType); hold on; grid on;
        lab = {'measured (NF->FF, no probe corr.)','nominal','+ pointing offset (fitted)','+ pointing + GP (in-sample)','+ pointing + GP (held-out)'};
        sty = {'k','b--','g:','r','m-.'};
        for j = 1:5, plot(elv,20*log10(max(curves(:,j)/max(curves(:,j)),1e-4)),sty{j},'LineWidth',1.4); end
        ylim([-50 3]); xlim([-90 90]); xlabel(xl); ylabel('|E| [dB, own max]'); title(ttl);
        if cutType == 1, legend(lab,'Location','south'); end
    end
end

%% NEAR-FIELD TOP VIEW (z = zProbe): measured vs theoretical vs GP-calibrated, plus deviations
nfShow = 1:min(S,3);  dBnf = 40;                              % states to show, dynamic range [dB]
XA = reshape(xa,size(XX));  YA = reshape(ya,size(XX));
aper = 0.5*Nx*dmm;                                            % half aperture [mm]
figure('Name','Near field top view','Position',[20 20 1600 250*numel(nfShow)+60]);
magF = @(v) reshape(sqrt(abs(v(1:Np)).^2+abs(v(Np+1:end)).^2),size(XX));
ttlNF = {'measured','theory (nominal)','|theory - meas|','pointing + GP (in-sample)','|cal - meas|'};
for ii = 1:numel(nfShow)
    s = nfShow(ii);  m = Mm(:,s);
    gN = G*Wc(:,s);                         gN = gN*((gN'*m)/(gN'*gN));      % best complex scale per state
    gC = G*(Wm(:,s).*(1+epsFit(:,s)));      gC = gC*((gC'*m)/(gC'*gC));
    ref = max(magF(m),[],'all');
    panels = {magF(m), magF(gN), magF(gN-m), magF(gC), magF(gC-m)};
    fprintf('NF state (%g,%g): relative complex error theory %.3f | GP (in-sample) %.3f\n',azc(s),elc(s),norm(gN-m)/norm(m),norm(gC-m)/norm(m));
    for j = 1:5
        subplot(numel(nfShow),5,(ii-1)*5+j);
        surf(XA,YA,zeros(size(XA)),20*log10(max(panels{j}/ref,10^(-dBnf/20))),'EdgeColor','none');
        view(2); axis equal tight; caxis([-dBnf 0]); colormap(gca,jet(256)); colorbar; hold on;
        plot3([-1 1 1 -1 -1]*aper,[-1 -1 1 1 -1]*aper,10*ones(1,5),'w-','LineWidth',1);
        title(ttlNF{j},'FontSize',8);
        if j == 1, ylabel(sprintf('state (%g,%g)\ny [mm]',azc(s),elc(s))); end
        if ii == numel(nfShow), xlabel('x [mm]'); end
    end
end

%% EXCITATION CORRECTIONS ON THE SCAN GRID (and optional array-SWE kernel)
u0 = sind(th0).*cosd(ph0);  v0 = sind(th0).*sind(ph0);
Sall = numel(u0);  epsAll = zeros(P,Sall);
[du0,dv0] = predictPointing(U,V,dU,dV,u0,v0,lpPt,lamPt);       % pointing offset on the scan grid
for s = 1:Sall
    epsAll(:,s) = gpCov(mkPts(off,u0(s),v0(s),k,d,idxA),ptsFit,hp)*zFit;
end
save('kernelGP_result.mat','epsAll','epsFit','hp','alpha','azc','elc','azS','elS','g','cj','th0','ph0','fMeas','dU','dV','du0','dv0');
if buildKc
    tf = 'Tt_cache.mat';                            % array-SWE transfer matrix is cached (delete / rebuildLib to redo)
    if isfile(tf) && ~rebuildLib
        Tc = load(tf);  Tt = Tc.Tt;  Nk = Tc.Nk;
    else
        [Tt,Nk] = buildTt(Qel,off,Nel,k,c,rPatch,sphereSafety,NkMargin,lambda,dLibMin);
        save(tf,'Tt','Nk','fMeas','Nel','Nx','-v7.3');
    end
    Wall = exp(-1j*k*d*(idxA(:,1)*u0.'+idxA(:,2)*v0.'));
    Wallc = exp(-1j*k*d*(idxA(:,1)*(u0+du0).'+idxA(:,2)*(v0+dv0).'));
    Kt = Tt*Wall;                                   % nominal kernel (before GP)
    Kc = Tt*(Wallc.*(1+epsAll));                    % calibrated kernel (pointing offset + GP excitation errors)
    save('kernelGP_result.mat','Kc','Kt','Tt','Nk','-append','-v7.3');
    dKern = (vecnorm(Kc-Kt)./vecnorm(Kt)).';
    fprintf('Kernel change from GP: ||Kc-Kt||/||Kt|| median %.3f, max %.3f\n',median(dKern),max(dKern));

    % kernel images: before, after, difference (all re max|Kt|)
    nrm = max(abs(Kt(:)));
    figure('Name','Kernel before / after GP','Position',[40 40 1500 450]);
    subplot(1,3,1); imagesc(20*log10(max(abs(Kt)/nrm,1e-6)));        caxis([-60 0]); colorbar;
    title('|K| theory, before GP [dB]');  xlabel('scan state'); ylabel('array SWE mode');
    subplot(1,3,2); imagesc(20*log10(max(abs(Kc)/nrm,1e-6)));        caxis([-60 0]); colorbar;
    title('|K| after GP [dB]');           xlabel('scan state');
    subplot(1,3,3); imagesc(20*log10(max(abs(Kc-Kt)/nrm,1e-6)));     caxis([-60 0]); colorbar;
    title('|K_{GP}-K_{theory}| [dB re max|K|]'); xlabel('scan state');

    figure('Name','Kernel change per scan state','Position',[40 40 1100 420]);
    subplot(1,2,1); scatter(th0,dKern,24,mod(ph0,180),'filled'); grid on; colorbar;
    xlabel('\theta_0 [deg]'); ylabel('||K_{GP}-K|| / ||K||'); title('kernel change per scan state');
    subplot(1,2,2); semilogy(svd(Kt,'econ'),'b-o'); hold on; semilogy(svd(Kc,'econ'),'r-s'); grid on;
    xlabel('index'); ylabel('\sigma_i'); legend('before GP','after GP'); title('singular values');

    % far-field (u,v) maps of the measured states: kernel before / after GP, and their difference
    thg = 0:1:90;  phg = 0:2:360;  [TTg,PPg] = ndgrid(thg,phg);
    thE = max(TTg(:),0.1)*pi/180;  phE = PPg(:)*pi/180;
    [~,EtM,EpM] = evalSWE(Nk,k,c,rff*ones(numel(thE),1),thE,phE,[Tt*Wc, Tt*(Wm.*(1+epsFit))],chunk);
    MagM = sqrt(abs(EtM).^2+abs(EpM).^2);  clear EtM EpM
    Um = sind(TTg).*cosd(PPg);  Vm = sind(TTg).*sind(PPg);
    figure('Name','Kernel far field before / after GP','Position',[40 40 1300 330*numel(nfShow)]);
    for ii = 1:numel(nfShow)
        s = nfShow(ii);
        Dn = reshape(MagM(:,s),size(TTg));  Dg = reshape(MagM(:,S+s),size(TTg));
        dn = 20*log10(max(Dn/max(Dn(:)),1e-2));  dg = 20*log10(max(Dg/max(Dg(:)),1e-2));
        pan = {dn,dg,dg-dn};  tt3 = {'before GP [dB]','after GP [dB]','after - before [dB]'};  cl = {[-40 0],[-40 0],[-10 10]};
        for j = 1:3
            subplot(numel(nfShow),3,(ii-1)*3+j);
            surf(Um,Vm,zeros(size(Um)),pan{j},'EdgeColor','none'); view(2); axis equal tight; caxis(cl{j}); colorbar; colormap(gca,jet(256)); hold on;
            plot3(U(s),V(s),10,'wx','MarkerSize',9,'LineWidth',1.5); plot3(U(s)+dU(s),V(s)+dV(s),10,'ko','MarkerSize',8,'LineWidth',1.5);
            xlabel('u'); ylabel('v'); title(sprintf('%s, state (%g,%g)',tt3{j},azc(s),elc(s)),'FontSize',8);
        end
    end
end

%% LOCAL FUNCTIONS: GP / measurement
function s = angStr(a), if a < 0, s = sprintf('m%d',abs(a)); else, s = sprintf('%d',a); end, end

function [Ex,Ey,x,y] = loadPair(folder,pol,az,el,fMeas)
    nm = sprintf('NF%s_255_%%s_%s_%s.mat',pol,angStr(az),angStr(el));
    sx = load(fullfile(folder,sprintf(nm,'X')),'S21','X','Y','frequencies');
    sy = load(fullfile(folder,sprintf(nm,'Y')),'S21');
    [~,iF] = min(abs(sx.frequencies-fMeas));
    x = sx.X(1,:);  y = sx.Y(:,1);  ny = numel(y);  nx = numel(x);
    Ex = reshape(sx.S21(iF,:),ny,nx);  Ey = reshape(sy.S21(iF,:),ny,nx);
    Ex(:,2:2:end) = flipud(Ex(:,2:2:end));  Ey(:,2:2:end) = flipud(Ey(:,2:2:end));   % serpentine
end

function Mm = stackData(M,Exs,Eys,cj)
    S = numel(Exs);  Np = numel(Exs{1});  Mm = zeros(2*Np,S);
    for s = 1:S
        ea = M*[Exs{s}(:).'; Eys{s}(:).'];
        m = [ea(1,:).'; ea(2,:).'];
        if cj, m = conj(m); end
        Mm(:,s) = m;
    end
end

function [u,v] = steer(az,el,azS,elS)
u = sind(azS*az);  v = sind(elS*el);     % per-axis phase gradient: u = sin(az), v = sin(el)
end

function r = relres(G,m,w)
    g = G*w;  al = (g'*m)/(g'*g);  r = norm(m-al*g)/norm(m);
end

function G = buildG(Pp,off,Qel,Nel,k,c)
% [Ex;Ey] of every embedded element at the points Pp [mm, array frame], from the element-centred SWE
    P = size(off,1);  Np = size(Pp,1);  G = zeros(2*Np,P);
    for p = 1:P
        rel = [Pp(:,1)-off(p,1), Pp(:,2)-off(p,2), Pp(:,3)];
        rr = vecnorm(rel,2,2);  tt = acos(rel(:,3)./rr);  ff = atan2(rel(:,2),rel(:,1));
        [Fr,Ft,Fp] = swfModes(Nel,k,rr*1e-3,tt,ff,c);
        fx = sin(tt).*cos(ff).*Fr + cos(tt).*cos(ff).*Ft - sin(ff).*Fp;
        fy = sin(tt).*sin(ff).*Fr + cos(tt).*sin(ff).*Ft + cos(ff).*Fp;
        G(:,p) = [fx; fy]*Qel(:,p);
    end
end

function [Et,Ep] = ffElements(Qel,off,Nel,k,c,th,ph,rmm)
% far-field theta/phi components of every embedded element (n x P), element-centred SWE evaluated at r = rmm
    n = numel(th);  P = size(off,1);  Et = complex(zeros(n,P));  Ep = Et;
    Pp = rmm*[sin(th).*cos(ph), sin(th).*sin(ph), cos(th)];
    for p = 1:P
        e = elementOp(Nel,k,c,Pp,th,ph,off(p,:))*Qel(:,p);
        Et(:,p) = e(n+1:2*n);  Ep(:,p) = e(2*n+1:end);
    end
end

function m = ffFromNF(Ex,Ey,xa,ya,k,uq,vq,th,ph)
% far-field magnitude from the tangential near field by direct plane-wave spectrum (e^{+jwt}: exp(+j k_t.r))
    A  = exp(1j*k*(uq(:)*(xa.'*1e-3) + vq(:)*(ya.'*1e-3)));
    Fx = A*Ex(:);  Fy = A*Ey(:);
    Eth = cos(ph).*Fx + sin(ph).*Fy;
    Eph = cos(th).*(-sin(ph).*Fx + cos(ph).*Fy);
    m = sqrt(abs(Eth).^2+abs(Eph).^2);
end

function [Er,Et,Ep] = evalSWE(Nk,k,c,r,th,ph,Ksel,chunk)
% array-SWE field components (r [m], th, ph [rad]) for coefficient columns Ksel, in chunks
    n = numel(r);  nS = size(Ksel,2);
    Er = complex(zeros(n,nS));  Et = Er;  Ep = Er;
    for i0 = 1:chunk:n
        ii = i0:min(i0+chunk-1,n);
        [Fr,Ft,Fp] = swfModes(Nk,k,r(ii),th(ii),ph(ii),c);
        Er(ii,:) = Fr*Ksel;  Et(ii,:) = Ft*Ksel;  Ep(ii,:) = Fp*Ksel;
    end
end

function pts = mkPts(off,U,V,k,d,idxA)
    S = numel(U);  P = size(off,1);
    pts.p  = repmat((1:P).',S,1);   pts.xy = repmat(off,S,1);
    pts.u  = repelem(U(:),P,1);     pts.v  = repelem(V(:),P,1);   % (P,1) keeps a column even for scalar U
    pts.psi = k*d*(repmat(idxA(:,1),S,1).*pts.u + repmat(idxA(:,2),S,1).*pts.v);
end

function C = gpCov(a,b,hp)
    dx = a.xy(:,1)-b.xy(:,1).';  dy = a.xy(:,2)-b.xy(:,2).';
    same = double(a.p == b.p.');
    Ks = hp.s0^2*(hp.rho*exp(-(dx.^2+dy.^2)/(2*hp.lx^2)) + (1-hp.rho)*same);
    switch hp.mode
        case 'angle', Kd = hp.s1^2*same.*exp(-((a.u-b.u.').^2+(a.v-b.v.').^2)/(2*hp.lu^2));
        case 'phase', Kd = hp.s1^2*exp(-2*sin((a.psi-b.psi.')/2).^2/hp.lpsi^2);
        otherwise, error('hp.mode');
    end
    C = Ks + Kd;
end

function [e,z,alpha] = gpFit(G,Mm,Wm,pts,hp,nIt)
% joint posterior mean of eps for all states; z = Sigma^-1 e (prediction: eps* = C(*,train) z)
    [Mn,S] = size(Mm);  P = size(G,2);
    C = gpCov(pts,pts,hp) + 1e-9*eye(P*S);
    epsM = zeros(P,S);  alpha = zeros(1,S);
    for it = 1:nIt
        Hc = cell(S,1);  rhs = zeros(P*S,1);
        for s = 1:S
            g = G*(Wm(:,s).*(1+epsM(:,s)));
            alpha(s) = (g'*Mm(:,s))/(g'*g);
            B = alpha(s)*(G.*Wm(:,s).');
            r = Mm(:,s) - alpha(s)*(G*Wm(:,s));
            s2 = (hp.noiseRel*norm(Mm(:,s))/sqrt(Mn))^2;
            Hc{s} = sparse(B'*B/s2);
            rhs((s-1)*P+(1:P)) = B'*r/s2;
        end
        H = blkdiag(Hc{:});
        e = (speye(P*S) + C*H) \ (C*rhs);
        z = rhs - H*e;
        epsM = reshape(e,P,S);
    end
end

function [rc,rn,rp,epsHold,WHold] = cvRun(G,Mm,Wc,Wm,U,V,dU,dV,hp,off,k,d,idxA,nIt,lp,lam)
% leave-one-state-out: pointing offset AND eps of the held-out state are predicted from the other states only
    S = size(Mm,2);  P = size(G,2);  rc = zeros(1,S);  rn = rc;  rp = rc;  epsHold = zeros(P,S);  WHold = epsHold;
    for h = 1:S
        tr = setdiff(1:S,h);
        [duh,dvh] = predictPointing(U(tr),V(tr),dU(tr),dV(tr),U(h),V(h),lp,lam);
        Wh = exp(-1j*k*d*(idxA(:,1)*(U(h)+duh)+idxA(:,2)*(V(h)+dvh)));
        pts = mkPts(off,U(tr),V(tr),k,d,idxA);
        [~,z] = gpFit(G,Mm(:,tr),Wm(:,tr),pts,hp,nIt);
        eh = gpCov(mkPts(off,U(h),V(h),k,d,idxA),pts,hp)*z;
        epsHold(:,h) = eh;  WHold(:,h) = Wh;
        rn(h) = relres(G,Mm(:,h),Wc(:,h));
        rp(h) = relres(G,Mm(:,h),Wh);
        rc(h) = relres(G,Mm(:,h),Wh.*(1+eh));
    end
end

function [dU,dV] = fitPointing(G,Mm,U,V,k,d,idxA,rng,step)
% per-state steering offset (du,dv): coarse grid search, then fminsearch, on the eps = 0 near-field residual
    S = size(Mm,2);  dU = zeros(S,1);  dV = dU;  gv = -rng:step:rng;
    Wf = @(u,v) exp(-1j*k*d*(idxA(:,1)*u + idxA(:,2)*v));
    for s = 1:S
        best = inf;  p0 = [0 0];
        for a = gv
            for b = gv
                r = relres(G,Mm(:,s),Wf(U(s)+a,V(s)+b));
                if r < best, best = r; p0 = [a b]; end
            end
        end
        p = fminsearch(@(q) relres(G,Mm(:,s),Wf(U(s)+q(1),V(s)+q(2))),p0,optimset('TolX',1e-4,'TolFun',1e-6,'Display','off'));
        dU(s) = p(1);  dV(s) = p(2);
    end
end

function [du,dv] = predictPointing(Ut,Vt,dUt,dVt,Uq,Vq,lp,lam)
% kernel-ridge (= GP posterior mean, zero prior mean) interpolation of the pointing offsets over (u,v)
    Ut = Ut(:);  Vt = Vt(:);
    Kt = exp(-((Ut-Ut.').^2+(Vt-Vt.').^2)/(2*lp^2));
    w  = (Kt+lam*eye(numel(Ut)))\[dUt(:) dVt(:)];
    Kq = exp(-((Uq(:)-Ut.').^2+(Vq(:)-Vt.').^2)/(2*lp^2));
    dd = Kq*w;  du = dd(:,1);  dv = dd(:,2);
end

%% LOCAL FUNCTIONS: element library (copied from the kernel script)
function [Qel,dLibMin] = buildElementLib(cfg)
    Nx = cfg.Nx;  P = Nx^2;  dmm = cfg.dmm;  Nel = cfg.Nel;
    [IX,IY] = ndgrid(0:Nx-1,0:Nx-1);  idxA = [IX(:),IY(:)];
    elFiles = cell(P,1);
    for p = 1:P
        la = mapIdx(idxA(p,1),Nx,cfg.interiorMode);  lb = mapIdx(idxA(p,2),Nx,cfg.interiorMode);
        [LA,LB] = ndgrid(la,lb);  elFiles{p} = (LA(:)*4 + LB(:) + 1).';
    end
    wj = nDegVec(Nel).^cfg.pFit;  Q = zeros(2*Nel*(Nel+2),16);  dLibMin = inf;
    for f1 = 1:16
        a = floor((f1-1)/4);  b = mod(f1-1,4);
        fn = fullfile(cfg.folder4,patchName([a b],cfg.firstIsX));
        if ~isfile(fn), error('Library file missing: %s',fn); end
        Lc = loadLib(fn,cfg.org4,0);
        if f1 == 1, lib0 = Lc; elseif Lc.K ~= lib0.K || norm(Lc.P-lib0.P,'fro') > 1e-6, error('%s: different grid',fn); end
        cen = [a b]*dmm - cfg.org4(1:2);
        A4 = elementOp(Nel,cfg.k,cfg.c,Lc.P,Lc.th,Lc.ph,cen);
        Q(:,f1) = fitW(A4,Lc.E,cfg.lamB,wj);
        fprintf('  library %s: fit residual %.3f\n',patchName([a b],cfg.firstIsX),relL2c(A4*Q(:,f1),Lc.E));
        dLibMin = min(dLibMin,min(vecnorm([Lc.P(:,1)-cen(1),Lc.P(:,2)-cen(2),Lc.P(:,3)],2,2)));
    end
    Qel = zeros(size(Q,1),P);
    for p = 1:P, Qel(:,p) = mean(Q(:,elFiles{p}),2); end
end

function [Tt,Nk] = buildTt(Qel,off,Nel,k,c,rPatch,sphereSafety,NkMargin,lambda,dLibMin)
% array SWE fitted to the element fields on an observation sphere (as in the kernel script)
    P = size(off,1);
    Rcen = max(vecnorm(off,2,2));  Rarr = Rcen + rPatch;
    Rs = max(sphereSafety*Rarr,Rcen + dLibMin);
    Nk = ceil(k*Rarr*1e-3) + NkMargin;  npts = 2*(Nk+1)^2;
    ii = (0:npts-1).' + 0.5;  th = acos(1-2*ii/npts);  ph = mod(pi*(1+sqrt(5))*ii,2*pi);
    Ppos = Rs*[sin(th).*cos(ph), sin(th).*sin(ph), cos(th)];
    Eel = zeros(3*npts,P);
    for p = 1:P, Eel(:,p) = elementOp(Nel,k,c,Ppos,th,ph,off(p,:))*Qel(:,p); end
    [Fr,Ft,Fp] = swfModes(Nk,k,Rs*1e-3*ones(npts,1),th,ph,c);
    Ak = [Fr;Ft;Fp];  clear Fr Ft Fp
    Tt = fitMulti(Ak,Eel,lambda);
end

function w = nDegVec(N)
    J = 2*N*(N+2);  pp = (1:J).';  sM = 2-mod(pp,2);
    w = floor(sqrt((pp-sM)/2+1));
end

function Q = fitW(A,E,lambda,wj)
    J  = size(A,2);
    sc = 1./max(vecnorm(A,2,1),realmin);
    As = A.*sc;
    x  = [As; lambda*normest(As,1e-2)*diag(wj)] \ [E; zeros(J,size(E,2))];
    Q  = x.*sc.';
end

function Q = fitMulti(A,E,lambda)
    J  = size(A,2);
    sc = 1./max(vecnorm(A,2,1),realmin);
    As = A.*sc;
    x  = [As; lambda*normest(As,1e-2)*eye(J)] \ [E; zeros(J,size(E,2))];
    Q  = x.*sc.';
end

function nm = patchName(ixy,firstIsX)
    if firstIsX, nm = sprintf('NF_p%d%d.txt',ixy(1),ixy(2));
    else,        nm = sprintf('NF_p%d%d.txt',ixy(2),ixy(1)); end
end

function lst = mapIdx(n,N,mode)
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
    nz = sqrt(abs(Er).^2+abs(Et).^2+abs(Ep).^2)>0;
    if ~any(nz), sel = false(size(r)); return; end
    xl = [min(xyz(nz,1)),max(xyz(nz,1))];
    yl = [min(xyz(nz,2)),max(xyz(nz,2))];
    zl = [min(xyz(nz,3)),max(xyz(nz,3))];
    onSurf = abs(xyz(:,1)-xl(1))<1e-9 | abs(xyz(:,1)-xl(2))<1e-9 | ...
             abs(xyz(:,2)-yl(1))<1e-9 | abs(xyz(:,2)-yl(2))<1e-9 | ...
             abs(xyz(:,3)-zl(1))<1e-9 | abs(xyz(:,3)-zl(2))<1e-9;
    sel = onSurf & nz & r>=rmin;
end

function A = elementOp(N,k,c,Ppos,th,ph,cen)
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
    A = [ st.*cp.*fx + st.*sp.*fy + ct.*fz; ...
          ct.*cp.*fx + ct.*sp.*fy - st.*fz; ...
         -sp.*fx     + cp.*fy ];
end

function e = relL2c(Ef,Eg)
    e = norm(Ef-Eg)/max(norm(Eg),realmin);
end

function [m,mS] = cvMSE(G,Mm,Wc,Wm,U,V,dU,dV,h,off,k,d,idxA,nIt,lp,lam)
% leave-one-state-out held-out near-field MSE in dB (eq. 33), mean over states; mS = per state
[~,~,~,eH,WH] = cvRun(G,Mm,Wc,Wm,U,V,dU,dV,h,off,k,d,idxA,nIt,lp,lam);
S = size(Mm,2);  Np = size(Mm,1)/2;  mS = zeros(1,S);
for s = 1:S
    mm = Mm(:,s);  g = G*(WH(:,s).*(1+eH(:,s)));  g = g*((g'*mm)/(g'*g));
    mS(s) = 10*log10(norm(g-mm)^2/(2*Np*max(abs(mm(1:Np)).^2+abs(mm(Np+1:end)).^2)));
end
m = mean(mS);
end

function cm = divMap(n)
% blue-white-red diverging colormap (white = 0 dB / 0 deg)
h = n/2;  a = linspace(0,1,h).';  b = linspace(1,0,h).';
cm = [a a ones(h,1); ones(h,1) b b];
end
