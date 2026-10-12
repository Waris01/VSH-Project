% Reconstruction error vs. number of samples M and truncation order N.
% 
% For each near-field file, random subsets of M measured points are fitted with
% truncation N and the field is reconstructed at ALL points (median over nRep subsets).
% One figure per file with four panels: (1) MSE in dB (Eq. 4 of the EuMW 2026 VSH
% paper), (2) median pointwise relative error of |E|, (3) earth mover's distance and
% (4) KL divergence between the |E|^distExp distributions of GT and reconstruction.
% Colour scales and contour levels are common to all files. An extra figure shows the
% mode spectrum (power per degree n, cumulative sum, N90/N99) of each file.
%
% Data:      files{} = enlarged-box CST exports, e.g. 'Nearfield/(30,0).txt'
% Settings:  files, Nlist, nM/Mmin, nRep, lambda, mseComplex, mseNorm, emdMethod, Nspec
% Produces:  one heatmap figure per file, one mode-spectrum figure, console summary
%            (best MSE / median error, N90, N99, TE/TM share)
% Needs:     loadNearField, swfModes, legendreNorm.
%            Optimization Toolbox (linprog) for the exact EMD; otherwise sliced EMD
%            (~0.45x the exact value, same trends).
% Notes:     rng(0) is reset per file so all files use the same random subsets.
%            In dB, MSE and RMSE give the same number.
% Related:   ModeTriangles, KernelBuild
clear; clc;

% settings 
files     = {'Nearfield/(0,0).txt','Nearfield/(30,0).txt','Nearfield/(60,0).txt'};   % CST exports
origin    = [5.5 5.5 0.133];        % mm, centre of the minimum sphere around the array
f         = 15e9;  k = 2*pi*f/299792458;  c = 4;      % e^{+j w t} -> h_n^(2)
rmin      = 15e-3;                  % [m] only points outside the enclosing sphere
useVolume = false;                  % false: box surface (as NearFieldPlots.m); true: all grid points
lambda    = 1e-6;                   % Tikhonov weight of the fit
Nlist     = 4:2:16;                 % truncation orders (y-axis)
nM        = 8;   Mmin = 100;        % number of M values (log spaced from Mmin to all points)
nRep      = 3;                      % random subsets per (N,M); the MEDIAN is plotted
mseComplex = true;                  % true: MSE of the complex [Er;Etheta;Ephi] (as in the paper); false: MSE of |E|
mseNorm    = true;                  % true: normalise by the peak |E_GT|^2 (dB re peak); false: absolute units
medianComplex = false;              % false: pointwise error of |E|;  true: pointwise vector error
distExp   = 2;                      % distributions p ~ |E|^distExp
emdMethod = 'auto';                 % 'auto' | 'exact' | 'sliced'
emdBin    = 10;                     % [mm] voxel size for the EMD support
nProj     = 200;                    % projections of the sliced EMD
qfloor    = 1e-12;                  % floor of q in the KL divergence
Nspec     = 16;                     % truncation of the fit used for the mode spectrum (<= max(Nlist))
layout    = [2 2];                  % subplot layout of the heatmap figures ([1 4] = one row)

nF = numel(files);  nN = numel(Nlist);  Nmax = max(Nlist);  Nspec = min(Nspec,Nmax);
useLP = strcmp(emdMethod,'exact') || (strcmp(emdMethod,'auto') && exist('linprog','file')==2);
if useLP
    lpOpts  = optimoptions('linprog','Display','none');
    emdName = 'Earth mover''s distance';
    fprintf('EMD: exact (linprog)\n');
else
    emdName = 'Earth mover''s distance (sliced)';
    fprintf('EMD: sliced (no Optimization Toolbox), %d projections\n', nProj);
end
Zall = cell(nF,1);  Mall = cell(nF,1);  Espec = cell(nF,1);

%% sweep over the files 
for iF = 1:nF
    file = files{iF};
    if ~isfile(file), error('File not found: %s', file); end
    rng(0);                                   % same random subsets for every file
    fprintf('\n=== %s ===\n', file);

    % data
    [r,th,ph,Er,Et,Ep,xyz_c] = loadNearField(file, origin);   % r [m], xyz_c [mm] re-centred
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
    r = r(sel); th = th(sel); ph = ph(sel);  Er = Er(sel); Et = Et(sel); Ep = Ep(sel);
    Ppos = xyz_c(sel,:);                                      % [mm]
    K = numel(r);
    fprintf('%d points, r = %.1f..%.1f mm\n', K, 1e3*min(r), 1e3*max(r));
    Mlist = unique(round(logspace(log10(Mmin), log10(K), nM)));
    nMi = numel(Mlist);

    % mode matrix for the largest N; modes with n <= N are the first J(N)=2N(N+2) columns
    [Fr,Ft,Fp] = swfModes(Nmax,k,r,th,ph,c);
    A = [Fr; Ft; Fp];  clear Fr Ft Fp
    Egt     = [Er; Et; Ep];
    Eabs_gt = sqrt(abs(Er).^2+abs(Et).^2+abs(Ep).^2);

    % MSE normalisation (paper Eq. 4): 1/nSamp * ||.||^2, optionally relative to the peak
    if mseNorm, Pref = max(Eabs_gt)^2; else, Pref = 1; end
    if mseComplex, nSamp = 3*K; else, nSamp = K; end

    % ground-truth distribution and EMD support
    p  = Eabs_gt.^distExp;  p = p/sum(p);   pm = p > 0;
    ijk = floor((Ppos - min(Ppos,[],1))/emdBin);
    [~,~,binIdx] = unique(ijk,'rows');
    B = max(binIdx);
    cent = zeros(B,3);
    for d = 1:3, cent(:,d) = accumarray(binIdx,Ppos(:,d),[B 1],@mean); end
    a = accumarray(binIdx,p,[B 1]);  a = a/sum(a);
    if useLP
        C   = sqrt((cent(:,1)-cent(:,1).').^2 + (cent(:,2)-cent(:,2).').^2 + (cent(:,3)-cent(:,3).').^2);
        Aeq = [kron(ones(1,B),speye(B)); kron(speye(B),ones(1,B))];   % row sums; column sums
        Aeq(end,:) = [];                                              % redundant constraint
    else
        U = randn(3,nProj);  U = U./vecnorm(U);
        [Ts,ord] = sort(Ppos*U,1);  gaps = diff(Ts,1,1);              % 1-D projections, sorted once
    end

    % sweep
    Res = nan(nN,nMi,nRep,4);  % MSE, median pointwise rel. error, EMD [mm], KL [nats]
    for iN = 1:nN
        N = Nlist(iN);  J = 2*N*(N+2);
        AN = A(:,1:J);
        for iM = 1:nMi
            M = Mlist(iM);
            for rep = 1:nRep
                idx  = randperm(K,M).';
                rows = [idx; K+idx; 2*K+idx];
                As = AN(rows,:);
                sc = 1./max(vecnorm(As,2,1),realmin);
                As = As.*sc;
                x  = [As; lambda*normest(As,1e-2)*eye(J)] \ [Egt(rows); zeros(J,1)];
                Q  = x.*sc.';
                Ef = AN*Q; % reconstruction at ALL points
                Eabs = sqrt(abs(Ef(1:K)).^2+abs(Ef(K+1:2*K)).^2+abs(Ef(2*K+1:end)).^2);
                if ~all(isfinite(Eabs)), continue; end

                % 1) MSE, relative to the peak if mseNorm
                if mseComplex, e2 = sum(abs(Ef-Egt).^2);
                else, e2 = sum((Eabs-Eabs_gt).^2); end
                m1 = e2/nSamp/Pref;
                
                % 2) median pointwise relative error
                if medianComplex
                    dE = sqrt(abs(Ef(1:K)-Er).^2+abs(Ef(K+1:2*K)-Et).^2+abs(Ef(2*K+1:end)-Ep).^2);
                else
                    dE = abs(Eabs-Eabs_gt);
                end
                mpt = median(dE./Eabs_gt);
                % distributions of the reconstruction
                q = Eabs.^distExp;  q = q/sum(q);
                
                % 3) earth mover's distance [mm]
                if useLP
                    bq = accumarray(binIdx,q,[B 1]);  bq = bq/sum(bq);
                    m3 = emdExact(C(:),Aeq,[a; bq(1:end-1)],B,lpOpts);
                else
                    m3 = mean(sum(abs(cumsum(p(ord)-q(ord),1)).*[gaps; zeros(1,nProj)],1));
                end
                
                % 4) KL divergence D_KL(P_GT || P_rec)
                m4 = sum(p(pm).*log(p(pm)./max(q(pm),qfloor)));
                Res(iN,iM,rep,:) = [m1 mpt m3 m4];
            end
        end
        fprintf('  N = %2d done\n', N);
    end
    Z = squeeze(median(Res,3,'omitnan'));                             % nN x nMi x 4
    Zall{iF} = Z;  Mall{iF} = Mlist;
    [~,i1] = min(reshape(Z(:,:,1),[],1));  [iN1,iM1] = ind2sub([nN nMi],i1);
    fprintf('Best MSE %.1f dB at N = %d, M = %d\n', 10*log10(Z(iN1,iM1,1)), Nlist(iN1), Mlist(iM1));
    [~,i2] = min(reshape(Z(:,:,2),[],1));  [iN2,iM2] = ind2sub([nN nMi],i2);
    fprintf('Best median pointwise error %.3f (%.1f dB) at N = %d, M = %d\n', Z(iN2,iM2,2), 20*log10(Z(iN2,iM2,2)), Nlist(iN2), Mlist(iM2));

    % mode spectrum: fit to ALL points with truncation Nspec, power per degree n
    Js = 2*Nspec*(Nspec+2);
    As = A(:,1:Js);  sc = 1./max(vecnorm(As,2,1),realmin);  As = As.*sc;
    x  = [As; lambda*normest(As,1e-2)*eye(Js)] \ [Egt; zeros(Js,1)];
    Qs = x.*sc.';
    En = zeros(Nspec,3);                                              % total, s=1 (TE), s=2 (TM)
    for n = 1:Nspec
        jj = (2*n^2-1):(2*n^2+4*n);                                   % all (s,m) of degree n
        En(n,1) = sum(abs(Qs(jj)).^2);
        En(n,2) = sum(abs(Qs(jj(1:2:end))).^2);                       % odd j  -> s = 1
        En(n,3) = sum(abs(Qs(jj(2:2:end))).^2);                       % even j -> s = 2
    end
    Espec{iF} = En;
    cumP = cumsum(En(:,1))/sum(En(:,1));
    fprintf('Mode spectrum (N = %d fit): N90 = %d, N99 = %d, TE share %.2f, TM share %.2f\n', ...
            Nspec, find(cumP>=0.90,1), find(cumP>=0.99,1), sum(En(:,2))/sum(En(:,1)), sum(En(:,3))/sum(En(:,1)));
end

%% plots: one figure per file, common scales 
if mseNorm, mseTtl = 'MSE of E (re peak |E|^2)'; else, mseTtl = 'MSE of E'; end
tf  = {@(Z) 10*log10(Z), @(Z) 20*log10(Z), @(Z) log10(Z), @(Z) 10*log10(Z)};
ttl = {mseTtl, 'Median pointwise rel. error of |E|', [emdName ' of |E|^{' num2str(distExp) '}'], ...
       ['KL divergence D_{KL}(GT||rec) of |E|^{' num2str(distExp) '}']};
cbl = {'MSE [dB]','error [dB]','log_{10} EMD [mm]','10 log_{10} KL [dB nats]'};
nm  = numel(tf);
lim = zeros(nm,2);  levels = cell(nm,1);
for m = 1:nm
    allv = [];
    for iF = 1:nF, allv = [allv; reshape(tf{m}(Zall{iF}(:,:,m)),[],1)]; end %#ok<AGROW>
    lim(m,:) = [min(allv) max(allv)];
    step = round((lim(m,2)-lim(m,1))/10,1,'significant');  if step <= 0, step = 1; end
    levels{m} = floor(lim(m,1)/step)*step : step : ceil(lim(m,2)/step)*step;
end
for iF = 1:nF
    figure('Name',files{iF},'Position',[20 60 520*layout(2) 440*layout(1)]);
    for m = 1:nm
        ax = subplot(layout(1),layout(2),m);
        plotHeat(ax,Mall{iF},Nlist,tf{m}(Zall{iF}(:,:,m)),levels{m},lim(m,:),ttl{m},cbl{m});
    end
    if exist('sgtitle','file'), sgtitle(strrep(files{iF},'_','\_')); end
end

%% mode spectrum 
leg = strrep(files,'_','\_');
figure('Name','Mode spectrum','Position',[60 100 1200 450]);
subplot(1,2,1); hold on; grid on;
for iF = 1:nF
    En = Espec{iF}(:,1);
    plot(1:Nspec,10*log10(En/sum(En)),'-o','LineWidth',1.5);
end
xlabel('degree n'); ylabel('power per degree [dB re total]'); ylim([-60 0]);
title(sprintf('Mode spectrum (fit with N = %d to all points)',Nspec)); legend(leg,'Location','northeast');
subplot(1,2,2); hold on; grid on;
for iF = 1:nF
    En = Espec{iF}(:,1);
    plot(1:Nspec,cumsum(En)/sum(En),'-o','LineWidth',1.5);
end
plot([1 Nspec],[0.99 0.99],'k:');  plot([1 Nspec],[0.90 0.90],'k:');
xlabel('degree n'); ylabel('cumulative power fraction'); ylim([0 1.01]);
title('Cumulative mode power (dotted: 90 %, 99 %)'); legend(leg,'Location','southeast');

%% functions 
function plotHeat(ax,M,N,Zdb,levels,lim,ttl,cblabel)
    [Cn,h] = contourf(ax,M,N,Zdb,levels);
    h.LineColor = [0.25 0.25 0.25];
    clabel(Cn,h,'FontSize',6);
    set(ax,'XScale','log');
    if lim(2) > lim(1), caxis(ax,lim); end
    cb = colorbar(ax);  ylabel(cb,cblabel);
    colormap(ax,'parula');
    xlabel(ax,'number of samples M');  ylabel(ax,'truncation order N');
    title(ax,ttl);
end

function d = emdExact(cvec,Aeq,beq,B,opts)
    [~,fval,flag] = linprog(cvec,[],[],Aeq,beq,zeros(B^2,1),[],opts);
    if flag > 0, d = fval; else, d = NaN; end
end