% Scan-state kernel K (J x S) of the 2x2 array and honest tests of its predictions.
%
% Fits SWE coefficients Q(u0,v0) directly with N = Nk for every scan state and stacks them
% into the kernel K = [Q_1 ... Q_S] (Jk x S). Physical model: K = T*W, with
% w_p = exp(j*Phi_p), Phi_p = -k r_p . u0 (P = 4 elements), so rank(K) <= P.
% Two predictors of Q at an unseen scan state are compared:
%     physics     : T = K_tr W_tr^H (W_tr W_tr^H + mu I)^-1,  Q = T w
%     data-driven : POD basis of K_tr + Gaussian-process interpolation over (u0,v0)
%
% Test splits: interpolation along rays (theta = 0,10,20,...), principal planes only,
% diagonals only, theta extrapolation (train theta <= thMax), leave-one-cut-out
% (unseen phi planes) and 4 well-chosen states (theta = 40, phi = 45/135/225/315).
% Errors are split into total (kernel vs measured) and kernel-induced (kernel vs direct
% SWE fit of that state); the floor (direct fit vs measured) is printed as well.
%
% Data:      one CST Cartesian export per scan state in 'folder', matched by 'pattern'
%            (default '(*,*)*.txt'); the name must contain "(theta,phi)" in degrees.
%            All files must be on the SAME point list. Negative theta is folded to
%            positive; duplicate (u,v) directions (e.g. theta = 0) are kept once.
% Settings:  folder, pattern, origin, Nk, Nfit16 (truncation check, 0 = skip), lambda,
%            rmin, d (element pitch), muT, Rtol (POD rank), sn2, ellGrid (GP length
%            scales), thMaxList, nProj, distExp; reconTargets / reconThMax / reconTrain
%            in the reconstruction section.
% Produces:  Figures: singular values (K and W_tr); test error vs theta per experiment;
%                     reconstructions (direct fit | physics | data-driven, |E| and error
%                     vs CST) for reconTargets; K, state-state and mode-mode correlation
%                     matrices; correlation of the broadside state with all states.
%            Console: floor error, truncation check, one row per experiment with
%                     cond(W_tr), noise amplification, and metrics (eps_Q, rel. L2 of |E|,
%                     median pointwise error, MSE/peak, sliced EMD [mm], KL) for both
%                     predictors, plus kernel-induced error and span residual rho.
% Needs:     loadNearField, swfModes, legendreNorm
% Notes:     Convention e^{+jwt}, c = 4 (h_n^(2)). Element order in W: (0,0) (0,1) (1,0)
%            (1,1), element (0,0) is the phase reference, both ports in phase.
%            Physics prediction needs rho ~ 0 (w inside span(W_tr)) and a modest noise
%            amplification. EMD is the sliced version (~0.45x the exact value).
%            Supersedes the first KernelBuild.m (N = 16 fit followed by truncation).
clear; clc;

%% settings 
folder   = 'Nearfield';                 % folder with the Cartesian exports
pattern  = '(*,*)*.txt';                % file-name pattern; the name must contain "(theta,phi)"
origin   = [5.5 5.5 0.133];             % mm, centre of the minimum sphere around the array
f        = 15e9;  k = 2*pi*f/299792458;  c = 4;      % e^{+j w t} -> h_n^(2)
d        = 11e-3;                       % element pitch [m]
Nk       = 8;                           % SWE truncation used for the kernel (fit directly with this N)
Nfit16   = 16;                          % only for the truncation check below (set 0 to skip)
lambda   = 1e-6;                        % Tikhonov weight of the SWE fit
rmin     = 15e-3;                       % [m] only points outside the enclosing sphere
muT      = 1e-8;                        % relative regularisation of the physics solve
Rtol     = 1e-2;                        % POD rank: sigma_i/sigma_1 > Rtol  (expect R ~ P = 4)
sn2      = 1e-8;                        % GP noise
ellGrid  = logspace(log10(0.05),log10(2),25);   % GP length scales in (u,v)
thMaxList = [30 60];                    % theta-extrapolation: train theta <= thMax
nProj    = 200;                         % projections of the sliced EMD
distExp  = 2;  qfloor = 1e-12;          % |E|^distExp distributions for EMD / KL
rng(0);

%% read the scan states 
L = dir(fullfile(folder,pattern));
if isempty(L), error('No files %s in %s', pattern, folder); end
th0 = nan(numel(L),1); ph0 = th0;
for i = 1:numel(L)
    t = regexp(L(i).name,'\(\s*([-+0-9.eE]+)\s*,\s*([-+0-9.eE]+)\s*\)','tokens','once');
    if isempty(t), continue; end
    th0(i) = str2double(t{1});  ph0(i) = str2double(t{2});
end
ok = ~isnan(th0);  L = L(ok);  th0 = th0(ok);  ph0 = ph0(ok);
neg = th0 < 0;  th0(neg) = -th0(neg);  ph0(neg) = ph0(neg) + 180;       % signed-theta fold
ph0 = mod(round(ph0,6),360);
u0 = sind(th0).*cosd(ph0);  v0 = sind(th0).*sind(ph0);
[~,keep] = unique(round([u0 v0],6),'rows','stable');                    % one file per (u,v)
L = L(keep); th0 = th0(keep); ph0 = ph0(keep); u0 = u0(keep); v0 = v0(keep);
S = numel(L);  fprintf('%d distinct scan states\n', S);

%% common set of measurement points, SWE fit per state 
f1 = fullfile(L(1).folder,L(1).name);
[r,th,ph,Er1,Et1,Ep1,xyz_c] = loadNearField(f1, origin);
raw = readmatrix(f1,'NumHeaderLines',2);  xyz = raw(:,1:3);
nz = sqrt(abs(Er1).^2+abs(Et1).^2+abs(Ep1).^2) > 0;
xl = [min(xyz(nz,1)) max(xyz(nz,1))];  yl = [min(xyz(nz,2)) max(xyz(nz,2))];  zl = [min(xyz(nz,3)) max(xyz(nz,3))];
onSurf = abs(xyz(:,1)-xl(1))<1e-9 | abs(xyz(:,1)-xl(2))<1e-9 | abs(xyz(:,2)-yl(1))<1e-9 | abs(xyz(:,2)-yl(2))<1e-9 | abs(xyz(:,3)-zl(1))<1e-9 | abs(xyz(:,3)-zl(2))<1e-9;
sel = onSurf & nz & r >= rmin;
r = r(sel); th = th(sel); ph = ph(sel);  Ppos = xyz_c(sel,:);  K = numel(r);
fprintf('%d points, r = %.1f..%.1f mm\n', K, 1e3*min(r), 1e3*max(r));

Egt = zeros(3*K,S);
for s = 1:S
    [~,~,~,Er,Et,Ep] = loadNearField(fullfile(L(s).folder,L(s).name), origin);
    if numel(Er) ~= numel(sel), error('%s: different grid than the first file', L(s).name); end
    Egt(:,s) = [Er(sel); Et(sel); Ep(sel)];
end
Eabs_gt = sqrt(abs(Egt(1:K,:)).^2 + abs(Egt(K+1:2*K,:)).^2 + abs(Egt(2*K+1:end,:)).^2);   % K x S

[Fr,Ft,Fp] = swfModes(Nk,k,r,th,ph,c);   Ak = [Fr; Ft; Fp];   Jk = size(Ak,2);   clear Fr Ft Fp
Kfull = fitMulti(Ak, Egt, lambda);                              % Jk x S, direct N = Nk fit
Eref  = Ak*Kfull;                                               % direct-fit field of every state
floorErr = zeros(S,1);
for s = 1:S, floorErr(s) = relL2abs(Eref(:,s),Egt(:,s),K); end
fprintf('Floor (direct N=%d fit vs measured): median %.3f, max %.3f\n', Nk, median(floorErr), max(floorErr));

if Nfit16 > Nk                                                  % truncation check on the first state
    [Fr,Ft,Fp] = swfModes(Nfit16,k,r,th,ph,c);  A16 = [Fr; Ft; Fp];  clear Fr Ft Fp
    Q16 = fitMulti(A16, Egt(:,1), lambda);
    e_trunc = relL2abs(Ak*Q16(1:Jk), Egt(:,1), K);
    fprintf('Truncation check (state 1): N=%d fit truncated to %d: %.3f   |   direct N=%d fit: %.3f\n', Nfit16, Nk, e_trunc, Nk, floorErr(1));
    clear A16 Q16
end

%% element weights
bx = -k*d*u0;  by = -k*d*v0;
W  = exp(1j*[zeros(S,1), by, bx, bx+by]).'; % P x S, order: (0,0) (0,1) (1,0) (1,1)
P  = size(W,1);

%% metric machinery (sliced EMD support) 
U = randn(3,nProj);  U = U./vecnorm(U);
[Ts,ordP] = sort(Ppos*U,1);  gaps = [diff(Ts,1,1); zeros(1,nProj)];
emd = struct('ord',ordP,'gaps',gaps);

%% experiments
phm  = mod(ph0,360);
isPr = mod(phm,90) < 1e-6 | mod(phm,90) > 90-1e-6; % principal planes (phi = 0, 90, 180, 270)
isDg = abs(mod(phm,90)-45) < 1e-6;                 % diagonal planes
E = struct('name',{},'tr',{});
E(end+1) = struct('name','interp: theta = 0,10,20,...','tr',mod(th0,10)==0);
E(end+1) = struct('name','train principal planes only','tr',isPr);
E(end+1) = struct('name','train diagonals only','tr',isDg);
for tm = thMaxList
    E(end+1) = struct('name',sprintf('theta extrapolation: train theta<=%g',tm),'tr',th0<=tm); %#ok<SAGROW>
end
cuts = unique(mod(phm,180)).';
for cc = cuts
    te = mod(phm,180)==cc & th0>0;
    if any(te) && any(~te), E(end+1) = struct('name',sprintf('leave plane out: phi=%g/%g',cc,cc+180),'tr',~te); end %#ok<SAGROW>
end
m4 = abs(th0-40)<1e-6 & isDg;
if nnz(m4) == 4, E(end+1) = struct('name','4 states: theta=40, phi=45,135,225,315','tr',m4); end

names = {'epsQ','relE|E|','median','MSE/peak','EMD[mm]','KL'};
fprintf('\n%-44s %4s %4s %9s %7s | %s\n','experiment','Ntr','Nte','cond(Wtr)','ampmax', ...
        'physics: epsQ relE med MSE EMD KL  ||  data: epsQ relE med MSE EMD KL   (mean over test states; kernel-vs-measured)');
Rs = struct('name',{},'te',{},'ph',{},'da',{},'amp',{},'sv',{});
Rs(numel(E)).name = '';
for ie = 1:numel(E)
    tr = find(E(ie).tr(:));  te = setdiff((1:S).',tr);
    if numel(tr) < 2 || isempty(te), continue; end
    Wtr = W(:,tr);  sv = svd(Wtr);
    mu  = muT*sv(1)^2;
    G   = Wtr'/(Wtr*Wtr' + mu*eye(P));                          % Str x P
    amp = vecnorm(G*W(:,te));                                   % noise amplification per test state
    cw  = sv(1)/max(sv(end),realmin);
    [Uw,sw] = svd(Wtr,'econ');  sw = diag(sw);  rW = sum(sw > 1e-6*sw(1));
    Pw  = Uw(:,1:rW);
    rho = vecnorm(W(:,te) - Pw*(Pw'*W(:,te)))/sqrt(P);          % part of w outside span(W_tr): unidentifiable bias

    % physics
    T   = (Kfull(:,tr)*Wtr')/(Wtr*Wtr' + mu*eye(P));
    Qph = T*W(:,te);
    % data-driven
    Qda = podGP(Kfull(:,tr), [u0(tr) v0(tr)], [u0(te) v0(te)], Rtol, ellGrid, sn2);

    Mph = zeros(numel(te),6);  Mda = Mph;  Mph_ref = Mph;  Mda_ref = Mph;
    for q = 1:numel(te)
        s = te(q);
        Mph(q,:)     = allMetrics(Ak*Qph(:,q), Egt(:,s), Kfull(:,s), Qph(:,q), K, Ppos, emd, distExp, qfloor);
        Mda(q,:)     = allMetrics(Ak*Qda(:,q), Egt(:,s), Kfull(:,s), Qda(:,q), K, Ppos, emd, distExp, qfloor);
        Mph_ref(q,1) = relL2abs(Ak*Qph(:,q), Eref(:,s), K);       % kernel-induced (vs direct fit of that state)
        Mda_ref(q,1) = relL2abs(Ak*Qda(:,q), Eref(:,s), K);
    end
    fprintf('%-44s %4d %4d %9.2g %7.2f | %.3f %.3f %.3f %.1e %.2f %.1e || %.3f %.3f %.3f %.1e %.2f %.1e\n', ...
        E(ie).name, numel(tr), numel(te), cw, max(amp), mean(Mph,1), mean(Mda,1));
    fprintf('%-44s %4s %4s %9s %7s | kernel-induced relE: physics %.3f   data %.3f   (floor %.3f)   max span-residual rho = %.2f\n', ...
        '', '', '', '', '', mean(Mph_ref(:,1)), mean(Mda_ref(:,1)), mean(floorErr(te)), max(rho));
    Rs(ie).name = E(ie).name;  Rs(ie).te = te;  Rs(ie).ph = Mph;  Rs(ie).da = Mda;  Rs(ie).amp = amp;
    Rs(ie).sv = sv;
end
fprintf('\nColumns: epsQ = ||Q_pred-Q_fit||/||Q_fit||; relE = L2 error of |E|; med = MEDIAN pointwise rel. error of |E|;\n');
fprintf('MSE/peak = mean((|E|-|E_gt|)^2)/max|E_gt|^2; EMD = sliced EMD (~0.45x exact); KL = D_KL(GT||pred) of |E|^%g.\n', distExp);
fprintf('rho = fraction of the weight vector w outside span(W_tr) (0 = identifiable); ampmax = noise amplification. Physics needs rho ~ 0 and a modest ampmax.\n');

%% figures 
figure('Name','Singular values');
subplot(1,2,1);  semilogy(svd(Kfull),'-o'); grid on; xlim([1 min(20,Jk)]);
xlabel('index'); ylabel('\sigma_i(K)'); title(sprintf('Kernel matrix K (%d x %d): physical rank <= %d',Jk,S,P));
subplot(1,2,2);  hold on; grid on;
for ie = 1:numel(Rs), if ~isempty(Rs(ie).sv), plot(1:P,Rs(ie).sv,'-o'); end, end
set(gca,'YScale','log'); xlabel('index'); ylabel('\sigma_i(W_{tr})'); title('Training weight matrices');
hasR = find(~cellfun(@isempty,{Rs.sv}));
legend({Rs(hasR).name},'Location','southwest','FontSize',6);

nE = numel(Rs);  figure('Name','Test error vs theta','Position',[20 60 1100 700]);
for ie = 1:nE
    if isempty(Rs(ie).te), continue; end
    subplot(ceil(nE/3),min(nE,3),ie);  hold on; grid on;
    te = Rs(ie).te;
    plot(th0(te),Rs(ie).ph(:,2),'o','MarkerFaceColor','auto');  plot(th0(te),Rs(ie).da(:,2),'s');
    plot(th0(te),floorErr(te),'k.');
    set(gca,'YScale','log'); xlabel('\theta [deg]'); ylabel('rel. error of |E|');
    title(strrep(Rs(ie).name,'_','\_'),'FontSize',8);
    if ie == 1, legend('physics','data-driven','floor (direct fit)','Location','best'); end
end

%% reconstructions of chosen scan states 
% The chosen states are left out of the training set. Training = all states with theta <= reconThMax
% (so the targets are interpolated, moderately extrapolated, and strongly extrapolated for the data-driven
% kernel; the physics kernel only needs rank(W_tr) = P). Change reconTrain to use any other rule.
reconTargets = [10 45;  45 45;  90 45];        % [theta phi] in degrees; the nearest measured state is used
reconThMax   = 60;                             % train on theta <= reconThMax (minus the targets)
reconTrain   = @(thd,phd) thd <= reconThMax;   % rule on (theta,phi) of every state
dBfloor      = -40;                            % colour range of |E| [dB re peak of the measurement]

nT = size(reconTargets,1);  tgt = zeros(nT,1);
for i = 1:nT
    [~,tgt(i)] = min(hypot(u0-sind(reconTargets(i,1))*cosd(reconTargets(i,2)), v0-sind(reconTargets(i,1))*sind(reconTargets(i,2))));
end
trR = find(reconTrain(th0,ph0));  trR = setdiff(trR,tgt);
Wtr = W(:,trR);  sv = svd(Wtr);  mu = muT*sv(1)^2;
fprintf('\nReconstruction: train on %d states (theta<=%g, targets removed), cond(W_tr) = %.2g\n', numel(trR), reconThMax, sv(1)/sv(end));
Tr  = (Kfull(:,trR)*Wtr')/(Wtr*Wtr' + mu*eye(P));
Qph = Tr*W(:,tgt);
Qda = podGP(Kfull(:,trR), [u0(trR) v0(trR)], [u0(tgt) v0(tgt)], Rtol, ellGrid, sn2);
fprintf('%-14s | %-10s %6s %6s %8s %7s %8s\n','target (th,ph)','method','relE','med','MSE/pk','EMD','KL');
for i = 1:nT
    s = tgt(i);  Eg = Egt(:,s);  pk = max(Eabs_gt(:,s));
    Ef = {Eref(:,s), Ak*Qph(:,i), Ak*Qda(:,i)};
    lab = {'direct fit','physics','data-driven'};
    Mi = zeros(3,6);
    for q = 1:3
        Mi(q,:) = allMetrics(Ef{q}, Eg, Kfull(:,s), Kfull(:,s), K, Ppos, emd, distExp, qfloor);   % epsQ unused here
    end
    for q = 1:3
        fprintf('(%3g,%3g)       | %-10s %6.3f %6.3f %8.1e %7.2f %8.1e\n', th0(s), ph0(s), lab{q}, Mi(q,2:6));
    end
    figure('Name',sprintf('Reconstruction (%g,%g)',th0(s),ph0(s)),'Position',[20 40 1350 800]);
    for q = 1:3
        a  = sqrt(abs(Ef{q}(1:K)).^2+abs(Ef{q}(K+1:2*K)).^2+abs(Ef{q}(2*K+1:end)).^2);
        subplot(2,3,q);  scatter3(Ppos(:,1),Ppos(:,2),Ppos(:,3),9,20*log10(max(a/pk,1e-6)),'filled');
        axis equal; view(2); caxis([dBfloor 0]); colorbar; title(sprintf('|E|, %s [dB]',lab{q})); colormap('jet'); %view(135,25);
        xlabel('x [mm]'); ylabel('y [mm]'); zlabel('z [mm]');
        subplot(2,3,3+q);
        b  = sqrt(abs(Eg(1:K)).^2+abs(Eg(K+1:2*K)).^2+abs(Eg(2*K+1:end)).^2);
        dE = 20*log10(max(abs(a-b)/pk,1e-6));
        scatter3(Ppos(:,1),Ppos(:,2),Ppos(:,3),9,dE,'filled');
        axis equal; view(2); caxis([-60 0]); colorbar; colormap('jet'); %view(135,25);
        title(sprintf('| |E_{rec}|-|E_{CST}| | / peak [dB], relE = %.3f',Mi(q,2)));
        xlabel('x [mm]'); ylabel('y [mm]'); zlabel('z [mm]');
    end
    if exist('sgtitle','file')
        sgtitle(sprintf('Scan state (\\theta,\\phi) = (%g,%g)^\\circ  |  columns: direct SWE fit (floor), physics kernel, data-driven kernel  |  top: |E| rec., bottom: error vs CST', th0(s), ph0(s)));
    end
end

%% visualise the kernel matrix K and its correlation matrices 
% K is J x S (modes x scan states), so it has no diagonal of its own. Two square matrices are built from it:
%   state-state :  G_s(i,j) = <Q_i,Q_j>/(|Q_i||Q_j|)   (S x S, a Gram / pattern-correlation matrix between scan states;
%                  diagonal = 1 = "autocorrelation", off-diagonal = cross-correlation of two scan states)
%   mode-mode   :  G_m = K K^H                          (J x J; diagonal = power per mode, off-diagonal = coupling
%                  between modes; for K = T W this is T (W W^H) T^H with W W^H the P x P array-geometry matrix)
[~,ordS] = sortrows([phm th0]);                        % states sorted by phi, then theta
Ks   = Kfull(:,ordS);
nrmS = vecnorm(Ks);
Gs   = (Ks'*Ks)./(nrmS.'*nrmS);                        % S x S, complex; |Gs| is plotted
Gm   = Ks*Ks';                                         % J x J
bndP = find(diff(phm(ordS)) ~= 0) + 0.5;               % boundaries between phi cuts
bndN = 2*(1:Nk-1).*((1:Nk-1)+2) + 0.5;                 % boundaries between degrees n
svK  = svd(Kfull);
fprintf('\nKernel matrix: top-%d singular values hold %.5f of the energy (rank-%d model); next 5: %.1e\n', P, sum(svK(1:P).^2)/sum(svK.^2), P, sum(svK(P+1:min(P+5,end)).^2)/sum(svK.^2));

figure('Name','Kernel matrix K and its correlation matrices','Position',[20 40 1500 480]);
subplot(1,3,1);  imagesc(20*log10(max(abs(Ks)/max(abs(Ks(:))),1e-6)));  caxis([-60 0]); colorbar;
hold on; for b = bndP, xline(b,'w:'); end
for b = bndN, yline(b,'w:'); end
xlabel('scan state (sorted by \phi, then \theta)'); ylabel('mode index j (ordered by degree n)');
title('|K| [dB re max]');
subplot(1,3,2);  imagesc(abs(Gs));  caxis([0 1]); colorbar; axis square; hold on;
for b = bndP, xline(b,'w:'); yline(b,'w:'); end
xlabel('scan state'); ylabel('scan state'); title('State-state correlation |<Q_i,Q_j>|/(|Q_i||Q_j|)');
subplot(1,3,3);  imagesc(10*log10(max(abs(Gm)/max(real(diag(Gm))),1e-6)));  caxis([-60 0]); colorbar; axis square; hold on;
for b = bndN, xline(b,'w:'); yline(b,'w:'); end
xlabel('mode index j'); ylabel('mode index j'); title('Mode-mode matrix |K K^H| [dB re max power]');

% correlation of the broadside state with every other scan state
i0 = find(th0 == 0, 1);
if ~isempty(i0)
    c0 = abs(Kfull(:,i0)'*Kfull)./(norm(Kfull(:,i0))*vecnorm(Kfull));
    figure('Name','Correlation with broadside'); scatter(th0,c0,12,mod(phm,180),'filled'); grid on;
    cb = colorbar; ylabel(cb,'\phi mod 180 [deg]'); xlabel('\theta [deg]'); ylabel('|<Q_{broadside},Q>| / (|.||.|)');
    title('Correlation of the broadside state with all scan states');
end

%% functions 
function Q = fitMulti(A, E, lambda)
    % Tikhonov least squares for several right-hand sides, with column scaling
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

function m = allMetrics(Ef, Eg, Qref, Qp, K, Ppos, emd, distExp, qfloor)
    % [epsQ, L2 rel. error of |E|, median pointwise rel. error, MSE/peak, sliced EMD [mm], KL]
    a = sqrt(abs(Ef(1:K)).^2+abs(Ef(K+1:2*K)).^2+abs(Ef(2*K+1:end)).^2);
    b = sqrt(abs(Eg(1:K)).^2+abs(Eg(K+1:2*K)).^2+abs(Eg(2*K+1:end)).^2);
    epsQ = norm(Qp-Qref)/norm(Qref);
    rel  = norm(a-b)/norm(b);
    med  = median(abs(a-b)./b);
    mse  = mean((a-b).^2)/max(b.^2);
    p = b.^distExp;  p = p/sum(p);  q = a.^distExp;  q = q/sum(q);
    e = mean(sum(abs(cumsum(p(emd.ord)-q(emd.ord),1)).*emd.gaps,1));
    pm = p > 0;
    kl = sum(p(pm).*log(p(pm)./max(q(pm),qfloor)));
    m = [epsQ rel med mse e kl];
end

function Qs = podGP(Ktr, Xtr, Xte, Rtol, ellGrid, sn2)
    % POD basis of Ktr, Gaussian-process (RBF) interpolation of the reduced coordinates over (u0,v0);
    % length scale picked by closed-form leave-one-out.
    [Uk,Sk,Vk] = svd(Ktr,'econ');  sg = diag(Sk);
    R  = max(1,sum(sg/sg(1) > Rtol));
    UR = Uk(:,1:R);
    C  = (Sk(1:R,1:R)*Vk(:,1:R)');                            % R x Str reduced coordinates
    D2 = (Xtr(:,1)-Xtr(:,1).').^2 + (Xtr(:,2)-Xtr(:,2).').^2;
    best = inf;  ellBest = ellGrid(1);
    for ell = ellGrid
        Kxx = exp(-D2/(2*ell^2)) + sn2*eye(size(D2,1));
        Ki  = inv(Kxx);                                       %#ok<MINV>
        res = (Ki*C.')./diag(Ki);                             % LOO residuals (Str x R)
        sc  = sum(abs(res(:)).^2);
        if sc < best, best = sc; ellBest = ell; end
    end
    Kxx = exp(-D2/(2*ellBest^2)) + sn2*eye(size(D2,1));
    D2s = (Xte(:,1)-Xtr(:,1).').^2 + (Xte(:,2)-Xtr(:,2).').^2;
    Ks  = exp(-D2s/(2*ellBest^2));                            % Ste x Str
    Cs  = (Ks*(Kxx\C.')).';                                   % R x Ste
    Qs  = UR*Cs;
end