% Theoretical (element-based) kernel vs. measured 2x2 kernel.
%
% Builds the measured kernel K_meas of the 2x2 array by fitting an N = Nk SWE to
% the box-surface near fields of all distinct scan states. Then predicts the same
% kernel from single-element patterns of the 4x4 array: each source patch is fitted
% with an element-centred SWE (order Nel), re-centred on the four 2x2 element
% positions, and refitted in the array-centred SWE to give the element transfer T_th.
% The kernel is K_th = T_th * W, with W the scan-state phase weights. A sweep over
% source-element variant (matched | interior | corner00) and Nel selects the
% configuration with the lowest median eps_Q = ||K_th - K_meas|| / ||K_meas||.
%
% Data:      folder  = 2x2 CST exports, e.g. 'Nearfield/(45,270).txt'
%            folder4 = 4x4 single-element exports, e.g. 'Broadside 4by4/NF_p03.txt'
% Settings:  f, d, Nk, lambda, rmin, muT, origin | origin4, rmin4, firstIsX, NelList,
%            lamB, varList, srcIdx
% Produces:  6 figures (|K| measured | theory | difference, eps_Q vs theta, field error
%            vs theta, variants vs Nel, singular values, element transfer T);
%            console: floor of the direct fit, constant-T bound, per-variant fit
%            residual and eps_Q, best configuration, kernel/field/T/SVD comparison
% Needs:     loadNearField, swfModes, surfaceSel, patchName, elementOp, fitMulti,
%            relL2abs
% Notes:     The best configuration is selected on the same data it is evaluated on,
%            so the reported eps_Q is optimistic. The constant-T bound (Kfull vs
%            Tme*W) is the best any element-transfer model can reach. Patch p00 is
%            assumed to sit at (0,0), and firstIsX sets the file index order
%            (NF_p<a><b>). Points with r < rmin (2x2) or r < rmin4 (4x4) are excluded.
% Related:  KernelTheory, NearFieldSWE, ErrorHeatmaps

clear; clc; close all;

%% settings, 2x2 / measured kernel (same as KernelTheory.m)
folder   = 'Nearfield';
pattern  = '(*,*)*.txt';
origin   = [5.5 5.5 0.133];             % mm, 2x2 array centre
f        = 15e9;  k = 2*pi*f/299792458;  c = 4;      % e^{+j w t} -> h_n^(2)
d        = 11e-3;                       % element pitch [m]
Nk       = 8;                           % SWE truncation of the kernel
lambda   = 1e-6;                        % Tikhonov weight of the array SWE fits
rmin     = 15e-3;                       % [m]
muT      = 1e-8;                        % relative regularisation for the measured T

%% settings, 4x4 single-element data
folder4  = 'Broadside 4by4';
firstIsX = true;                        % file NF_p<a><b>: true -> a = x index, b = y index; false -> a = y, b = x
origin4  = [1.5*d*1e3 1.5*d*1e3 0.133]; % mm, centre of the 4x4 array, assuming patch p00 sits at (0,0) as in the 2x2
rmin4    = 0;                           % [m] only keep 4x4 box points with r >= rmin4 (0 = all box-surface points)
NelList  = [1 2 3 4 5 6 8 10];          % element SWE orders to try
lamB     = 1e-4;                        % Tikhonov weight of the element fits
varList  = {'matched','interior','corner00'};
rng(0);

%% read the scan states of the 2x2 array
L = dir(fullfile(folder,pattern));
if isempty(L), error('No files %s in %s', pattern, folder); end
th0 = nan(numel(L),1); ph0 = th0;
for i = 1:numel(L)
    t = regexp(L(i).name,'\(\s*([-+0-9.eE]+)\s*,\s*([-+0-9.eE]+)\s*\)','tokens','once');
    if isempty(t), continue; end
    th0(i) = str2double(t{1});  ph0(i) = str2double(t{2});
end
ok = ~isnan(th0);  L = L(ok);  th0 = th0(ok);  ph0 = ph0(ok);
neg = th0 < 0;  th0(neg) = -th0(neg);  ph0(neg) = ph0(neg) + 180;
ph0 = mod(round(ph0,6),360);
u0 = sind(th0).*cosd(ph0);  v0 = sind(th0).*sind(ph0);
[~,keep] = unique(round([u0 v0],6),'rows','stable');
L = L(keep); th0 = th0(keep); ph0 = ph0(keep); u0 = u0(keep); v0 = v0(keep);
S = numel(L);  fprintf('%d distinct scan states\n', S);

%% 2x2 measurement points + measured kernel
f1 = fullfile(L(1).folder,L(1).name);
[r,th,ph,Er1,Et1,Ep1,xyz_c] = loadNearField(f1, origin);
raw = readmatrix(f1,'NumHeaderLines',2);  xyz = raw(:,1:3);
sel = surfaceSel(xyz,Er1,Et1,Ep1,r,rmin);
r = r(sel); th = th(sel); ph = ph(sel);  Ppos = xyz_c(sel,:);  K = numel(r);
fprintf('2x2: %d array points, r = %.1f..%.1f mm\n', K, 1e3*min(r), 1e3*max(r));

Egt = zeros(3*K,S);
for s = 1:S
    [~,~,~,Er,Et,Ep] = loadNearField(fullfile(L(s).folder,L(s).name), origin);
    if numel(Er) ~= numel(sel), error('%s: different grid than the first file', L(s).name); end
    Egt(:,s) = [Er(sel); Et(sel); Ep(sel)];
end
[Fr,Ft,Fp] = swfModes(Nk,k,r,th,ph,c);   Ak = [Fr; Ft; Fp];   clear Fr Ft Fp
Kfull = fitMulti(Ak, Egt, lambda);
floorErr = zeros(S,1);
for s = 1:S, floorErr(s) = relL2abs(Ak*Kfull(:,s),Egt(:,s),K); end
fprintf('Floor (direct N=%d fit vs measured): median %.3f, max %.3f\n', Nk, median(floorErr), max(floorErr));

%% 2x2 element weights, order (ix,iy) = (0,0) (0,1) (1,0) (1,1)
bx = -k*d*u0;  by = -k*d*v0;
W  = exp(1j*[zeros(S,1), by, bx, bx+by]).';
P  = size(W,1);
idx2 = [0 0; 0 1; 1 0; 1 1];  % (ix,iy) of the 2x2 elements
off  = (idx2 - 0.5)*d*1e3;    % mm, element centres rel. to 2x2 centre
sv0 = svd(W);  Tme = (Kfull*W')/(W*W' + muT*sv0(1)^2*eye(P));
epsBound = norm(Kfull - Tme*W,'fro')/norm(Kfull,'fro');
fprintf('Best any constant-T model can do (Kfull vs Tme*W): %.3f\n', epsBound);

%% 4x4 single-element data (only the patches that are used as source)
srcIdx = [0 0; 0 3; 3 0; 3 3; 1 1];  % (ix,iy) in the 4x4 array
nS = size(srcIdx,1);
pos4 = srcIdx*d*1e3 - origin4(1:2);  % mm, patch centres rel. to 4x4 centre
fa = fullfile(folder4, patchName(srcIdx(1,:),firstIsX));
[r4,th4,ph4,Er4,Et4,Ep4,xyz4c] = loadNearField(fa, origin4);
raw4 = readmatrix(fa,'NumHeaderLines',2);  xyz4 = raw4(:,1:3);
sel4 = surfaceSel(xyz4,Er4,Et4,Ep4,r4,rmin4);
r4 = r4(sel4); th4 = th4(sel4); ph4 = ph4(sel4);  P4 = xyz4c(sel4,:);  K4 = numel(r4);
fprintf('4x4: %d box points, r = %.1f..%.1f mm\n', K4, 1e3*min(r4), 1e3*max(r4));
E4 = zeros(3*K4,nS);
for s = 1:nS
    fn = fullfile(folder4, patchName(srcIdx(s,:),firstIsX));
    [~,~,~,Er,Et,Ep] = loadNearField(fn, origin4);
    if numel(Er) ~= numel(sel4), error('%s: different grid than %s', fn, fa); end
    E4(:,s) = [Er(sel4); Et(sel4); Ep(sel4)];
    pw = abs(Er(sel4)).^2 + abs(Et(sel4)).^2 + abs(Ep(sel4)).^2;       
    fprintf('  %s: power centroid (x,y) = (%.1f, %.1f) mm vs patch centre (%.1f, %.1f) mm\n', ...
            patchName(srcIdx(s,:),firstIsX), sum(pw.*P4(:,1))/sum(pw), sum(pw.*P4(:,2))/sum(pw), pos4(s,1), pos4(s,2));
end

% variant -> source patch (row of srcIdx) for each of the 4 elements of the 2x2
srcOf = struct('matched',[1 2 3 4], 'interior',[5 5 5 5], 'corner00',[1 1 1 1]);

%% sweep: variant x element order
nV = numel(varList)*numel(NelList);
tab = zeros(nV,5);  q = 0;  bestMed = inf;  
for Nel = NelList
    % element-centred fits of all source patches on the 4x4 points (independent of the variant)
    Qs = cell(1,nS);  resS = zeros(1,nS);
    for s = 1:nS
        A4 = elementOp(Nel,k,c,P4,th4,ph4,pos4(s,:));
        Qs{s}  = fitMulti(A4, E4(:,s), lamB);
        resS(s) = relL2abs(A4*Qs{s}, E4(:,s), K4);
    end
    A2 = cell(1,P);  for p = 1:P, A2{p} = elementOp(Nel,k,c,Ppos,th,ph,off(p,:)); end   % re-centred on 2x2 element p
    for iv = 1:numel(varList)
        vn = varList{iv};  so = srcOf.(vn);
        Eel = zeros(3*K,P);  for p = 1:P, Eel(:,p) = A2{p}*Qs{so(p)}; end
        Tt = fitMulti(Ak, Eel, lambda);
        Kt = Tt*W;
        eQ = vecnorm(Kt-Kfull)./vecnorm(Kfull);
        rowi = (iv-1)*numel(NelList) + find(NelList==Nel);
        tab(rowi,:) = [iv Nel mean(resS(so)) median(eQ) max(eQ)];
        fprintf('  %-8s Nel %2d : 4x4 element-fit residual %.3f | eps_Q median %.3f max %.3f\n', vn, Nel, tab(rowi,3:5));
        if median(eQ) < bestMed
            bestMed = median(eQ);  Kth = Kt;  Tth = Tt;  bestCfg = {vn, Nel};
        end
    end
end
fprintf('Best: variant = %s, Nel = %d  (selected on the same data it is evaluated on)\n', bestCfg{1}, bestCfg{2});

%% comparison (best configuration)
epsQ  = vecnorm(Kth-Kfull)./vecnorm(Kfull);
alpha = sum(conj(Kth).*Kfull,1)./sum(abs(Kth).^2,1);
epsQa = vecnorm(alpha.*Kth-Kfull)./vecnorm(Kfull);
nrm   = vecnorm(Kth)./vecnorm(Kfull);
Eth   = Ak*Kth;
relE  = zeros(1,S);  for s = 1:S, relE(s) = relL2abs(Eth(:,s),Egt(:,s),K); end
fprintf('\nKernel theory (4x4 elements) vs measured 2x2 kernel (N = %d, %d states)\n', Nk, S);
fprintf('  eps_Q            median %.3f  max %.3f   (constant-T bound %.3f)\n', median(epsQ), max(epsQ), epsBound);
fprintf('  eps_Q (scaled)   median %.3f  max %.3f\n', median(epsQa), max(epsQa));
fprintf('  ||K_th||/||K||   median %.2f   (1 = right level)\n', median(nrm));
fprintf('  rel. L2 of |E| vs measured: theory median %.3f max %.3f | floor (direct fit) median %.3f\n', median(relE), max(relE), median(floorErr));
fprintf('  T per element eps_T = %s\n', mat2str(vecnorm(Tth-Tme)./vecnorm(Tme),3));
svTh = svd(Kth);  svMe = svd(Kfull);
fprintf('  energy in top-%d singular values: theory %.5f  measured %.5f\n', P, sum(svTh(1:P).^2)/sum(svTh.^2), sum(svMe(1:P).^2)/sum(svMe.^2));

%% figures
[~,ordS] = sortrows([ph0 th0]);
ref = max(abs(Kfull(:)));
figure('Name','Theory vs measured kernel','Position',[20 40 1500 450]);
subplot(1,3,1); imagesc(20*log10(max(abs(Kfull(:,ordS))/ref,1e-6))); caxis([-60 0]); colorbar;
xlabel('scan state (sorted by \phi, \theta)'); ylabel('mode j'); title('|K| measured [dB]');
subplot(1,3,2); imagesc(20*log10(max(abs(Kth(:,ordS))/ref,1e-6))); caxis([-60 0]); colorbar;
xlabel('scan state'); ylabel('mode j'); title('|K| theory [dB, same reference]');
subplot(1,3,3); imagesc(20*log10(max(abs(Kth(:,ordS)-Kfull(:,ordS))/ref,1e-6))); caxis([-60 0]); colorbar;
xlabel('scan state'); ylabel('mode j'); title('|K_{th}-K_{meas}| [dB]');

figure('Name','Error vs theta'); hold on; grid on;
scatter(th0,epsQ,18,mod(ph0,180),'filled'); plot(th0,epsQa,'k.');
set(gca,'YScale','log'); xlabel('\theta [deg]'); ylabel('\epsilon_Q = ||K_{th}-K||/||K||');
cb = colorbar; ylabel(cb,'\phi mod 180 [deg]'); legend('as is','after optimal scale','Location','best');
title('Theoretical vs measured kernel, per scan state');

figure('Name','Field error vs theta'); hold on; grid on;
scatter(th0,relE,18,mod(ph0,180),'filled'); plot(th0,floorErr,'k.');
set(gca,'YScale','log'); xlabel('\theta [deg]'); ylabel('rel. L2 error of |E| vs CST');
cb = colorbar; ylabel(cb,'\phi mod 180 [deg]'); legend('theory kernel','direct SWE fit (floor)','Location','best');

figure('Name','Variants vs Nel'); hold on; grid on;
for iv = 1:numel(varList)
    rows = tab(:,1)==iv;
    plot(tab(rows,2), tab(rows,4), '-o', 'DisplayName', varList{iv});
end
yline(epsBound,'k--','constant-T bound','HandleVisibility','off');
xlabel('N_{el}'); ylabel('median \epsilon_Q'); legend('Location','best');
title('Source-element variant and element order');

figure('Name','Singular values'); semilogy(svMe,'-o'); hold on; semilogy(svTh,'-s'); grid on;
xlim([1 min(20,numel(svMe))]); legend('measured','theory'); xlabel('index'); ylabel('\sigma_i(K)');

figure('Name','Element transfer T');
subplot(1,2,1); imagesc(20*log10(max(abs(Tme)/max(abs(Tme(:))),1e-6))); caxis([-60 0]); colorbar; title('|T| measured'); xlabel('element'); ylabel('mode j');
subplot(1,2,2); imagesc(20*log10(max(abs(Tth)/max(abs(Tme(:))),1e-6))); caxis([-60 0]); colorbar; title('|T| theory');  xlabel('element'); ylabel('mode j');

%% functions
function nm = patchName(ixy, firstIsX)
    if firstIsX, nm = sprintf('NF_p%d%d.txt', ixy(1), ixy(2));
    else,        nm = sprintf('NF_p%d%d.txt', ixy(2), ixy(1)); end
end

function sel = surfaceSel(xyz,Er,Et,Ep,r,rmin)
% box-surface points with non-zero field and r >= rmin (same selection as KernelTheory.m)
    nz = sqrt(abs(Er).^2+abs(Et).^2+abs(Ep).^2) > 0;
    xl = [min(xyz(nz,1)) max(xyz(nz,1))];  yl = [min(xyz(nz,2)) max(xyz(nz,2))];  zl = [min(xyz(nz,3)) max(xyz(nz,3))];
    onSurf = abs(xyz(:,1)-xl(1))<1e-9 | abs(xyz(:,1)-xl(2))<1e-9 | abs(xyz(:,2)-yl(1))<1e-9 | abs(xyz(:,2)-yl(2))<1e-9 | abs(xyz(:,3)-zl(1))<1e-9 | abs(xyz(:,3)-zl(2))<1e-9;
    sel = onSurf & nz & r >= rmin;
end

function A = elementOp(N,k,c,Ppos,th,ph,cen)
% Design matrix (3K x J): element-centred SWE (centre cen = [x y] in mm, same frame as Ppos) evaluated at the points
% Ppos (mm), with the field expressed in the spherical components (r,theta,phi) of the frame the points (th,ph) refer to.
    st = sin(th); ct = cos(th); sp = sin(ph); cp = cos(ph);
    rel = [Ppos(:,1)-cen(1), Ppos(:,2)-cen(2), Ppos(:,3)];
    rr = vecnorm(rel,2,2);  tt = acos(rel(:,3)./rr);  ff = atan2(rel(:,2),rel(:,1));
    [Fr,Ft,Fp] = swfModes(N,k,rr*1e-3,tt,ff,c);
    fx = sin(tt).*cos(ff).*Fr + cos(tt).*cos(ff).*Ft - sin(ff).*Fp;
    fy = sin(tt).*sin(ff).*Fr + cos(tt).*sin(ff).*Ft + cos(ff).*Fp;
    fz = cos(tt).*Fr - sin(tt).*Ft;
    A = [ st.*cp.*fx + st.*sp.*fy + ct.*fz; ct.*cp.*fx + ct.*sp.*fy - st.*fz; -sp.*fx     + cp.*fy ];
end

function Q = fitMulti(A, E, lambda)
    J  = size(A,2);
    sc = 1./max(vecnorm(A,2,1),realmin);
    As = A.*sc;
    x  = [As; lambda*normest(As,1e-2)*eye(J)] \ [E; zeros(J,size(E,2))];
    Q  = x.*sc.';
end

function e = relL2abs(Ef,Eg,K)
    a = sqrt(abs(Ef(1:K)).^2+abs(Ef(K+1:2*K)).^2+abs(Ef(2*K+1:end)).^2);
    b = sqrt(abs(Eg(1:K)).^2+abs(Eg(K+1:2*K)).^2+abs(Eg(2*K+1:end)).^2);
    e = norm(a-b)/norm(b);
end
