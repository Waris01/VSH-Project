% Simulated far field of an Nx x Ny array using AF x EEP.
%
% The embedded element pattern (EEP) from CST is interpolated onto a fine
% grid (a 16x16 beam is only ~6 deg wide, so the 5 deg CST grid is too
% coarse), multiplied by the array factor (AF) and plotted at principal
% cuts and as theta-phi maps for a list of steering directions.
%
% Workflow:
%   1. Define array geometry and steering directions.
%   2. Load the EEP from CST and interpolate it onto a fine (theta, phi) grid.
%   3. For each steering direction: |E_tot| = |AF| * |EEP|, find the peak
%      and the scan loss relative to broadside.
%   4. Save pattern cuts (and optionally theta-phi maps) as PNGs.
%
% Requirements:
%   - FF_single.txt must be in the current directory or on the Matlab path.

clear; clc; close all;

%% Global parameters
f0         = 15e9;            % Operating frequency [Hz]
c0         = 299792458;       % Speed of light [m/s]
d_spacing  = 11e-3;           % Element spacing [m]
Nx         = 16;              % Elements along x
Ny         = 16;              % Elements along y
STEER_SIGN = -1;              % Sign convention of the steering phase

% Data handling 
NODATA_THRESHOLD_DB = -100;   % Values <= this are treated as "no data"
eep_file = 'FF_single.txt';   % Embedded element pattern file
out_dir  = 'AF16x16_plots';   % Output folder for saved figures

% Steering directions [theta0 phi0] in degrees 
steer_list = [ 0   0;
              20   0;   40   0;
              20 180;   40 180;
              20  90;   40  90;
              20 270;   40 270;
              20  45;   40  45;
              20 135;   40 135;
              20 225;   40 225];

% Cut planes
cut_planes = [0 45 90 135]; % Each plane spans theta = -90..90 using phi_c (theta > 0) and phi_c+180 (theta < 0).

% Fine evaluation grid 
theta_fine = 0:0.5:90;
phi_fine   = 0:1:359;

% Amplitude taper (uniform) 
amp_x = ones(1,Nx);
amp_y = ones(1,Ny);

% Plot settings
SHOW_FIGS = false;            % false: save PNGs only
PLOT_MAPS = true;             % also save a theta-phi map per steering
YLIM_DB   = [-50 0];          % y-limits of the cut plots [dB]
BEAM_TOL  = 0.5;              % Tolerance for beam marker in cut plots [deg]

% Native grid of the CST EEP file 
theta_eep = 0:5:180;
phi_eep   = 0:5:355;

%% Derived quantities
lambda0 = c0/f0;              % Wavelength [m]
k0      = 2*pi/lambda0;       % Wavenumber [rad/m]

if ~exist(out_dir, 'dir'), mkdir(out_dir); end
vis = 'off'; if SHOW_FIGS, vis = 'on'; end

%% Array geometry
% Element positions, centred on the origin (xy-plane)
xn = ((0:Nx-1) - (Nx-1)/2) * d_spacing;
yn = ((0:Ny-1) - (Ny-1)/2) * d_spacing;
[EX, EY] = meshgrid(xn, yn);
ex = EX(:);
ey = EY(:);

% Per-element amplitude weights (separable taper)
[AX, AY] = meshgrid(amp_x, amp_y);
w_amp = AX(:) .* AY(:);

fprintf('Array: %dx%d, d = %.2f lambda, aperture = %.1f x %.1f lambda\n', ...
    Nx, Ny, d_spacing/lambda0, Nx*d_spacing/lambda0, Ny*d_spacing/lambda0);

%% Load EEP and interpolate
fprintf('Loading embedded element pattern: %s\n', eep_file);
EEP = read_cst_farfield(eep_file, theta_eep, phi_eep, NODATA_THRESHOLD_DB);

% CST's folded convention only stores theta = 0 for phi = 0..180, so the
% theta = 0 row is NaN for phi > 180. At the pole the Ludwig-3 co/cross
% components are phi-independent, so fill the row from the phi = 0 value.
% (Otherwise the NaN -> 0 fallback below pulls the pattern to zero near
% theta = 0 for those phi columns and notches the broadside beam.)
if any(isnan(EEP.Eco_lin(1,:))) || any(isnan(EEP.Ecross_lin(1,:)))
    EEP.Eco_lin(1,:)    = EEP.Eco_lin(1,1);
    EEP.Ecross_lin(1,:) = EEP.Ecross_lin(1,1);
end

% Fine-grid query points (size: nTheta x nPhi)
[PHf, THf] = meshgrid(phi_fine, theta_fine);

% Periodic padding in phi (360 == 0); missing data -> 0 (no contribution)
phi_pad = [phi_eep 360];
Eco_pad = [EEP.Eco_lin,    EEP.Eco_lin(:,1)];
Exp_pad = [EEP.Ecross_lin, EEP.Ecross_lin(:,1)];
Eco_pad(isnan(Eco_pad)) = 0;
Exp_pad(isnan(Exp_pad)) = 0;

% Interpolate real and imaginary parts separately (complex field)
Eco_f = interp2(phi_pad, theta_eep, real(Eco_pad), PHf, THf, 'linear') + 1i*interp2(phi_pad, theta_eep, imag(Eco_pad), PHf, THf, 'linear');
Ecx_f = interp2(phi_pad, theta_eep, real(Exp_pad), PHf, THf, 'linear') + 1i*interp2(phi_pad, theta_eep, imag(Exp_pad), PHf, THf, 'linear');

EEP_mag = sqrt(abs(Eco_f).^2 + abs(Ecx_f).^2);    % |EEP| (linear)

%% Far field per steering
nS      = size(steer_list, 1);
Etot_dB = cell(nS,1);     % Total field [dB] per steering direction
peak_dB = zeros(nS,1);    % Peak level [dB]
pk_th   = zeros(nS,1);    % Theta of the peak [deg]
pk_ph   = zeros(nS,1);    % Phi of the peak [deg]

for s = 1:nS
    th0 = steer_list(s,1);
    ph0 = steer_list(s,2);

    AF = array_factor(THf, PHf, ex, ey, w_amp, k0, th0, ph0, STEER_SIGN);

    % |E_tot| = sqrt(|Eco*AF|^2 + |Ecross*AF|^2) = |AF| * |EEP|
    Etot_dB{s} = 20*log10(abs(AF) .* EEP_mag + eps);

    % Locate the peak of the pattern
    [peak_dB(s), imax] = max(Etot_dB{s}(:));
    [it, ip] = ind2sub(size(Etot_dB{s}), imax);
    pk_th(s) = theta_fine(it);
    pk_ph(s) = phi_fine(ip);
end

%% Scan loss summary
% Scan loss relative to the broadside beam (steering (0,0) if present,
% otherwise the first entry of steer_list)
ref_idx = find(steer_list(:,1)==0 & steer_list(:,2)==0, 1);
if isempty(ref_idx), ref_idx = 1; end
scan_loss = peak_dB - peak_dB(ref_idx);

fprintf('\n%-16s %-18s %-12s\n', 'Steering', 'Peak found', 'Rel. to bdsd');
for s = 1:nS
    fprintf('(%3g,%3g)        (%5.1f,%5.1f)      %6.2f dB\n', ...
        steer_list(s,1), steer_list(s,2), pk_th(s), pk_ph(s), scan_loss(s));
end

%% Plots
% Angle axis of the cuts: -90 ... 90 (negative side = phi + 180)
ang = [-fliplr(theta_fine(2:end)), theta_fine];

for s = 1:nS
    th0 = steer_list(s,1);
    ph0 = steer_list(s,2);
    D   = Etot_dB{s} - peak_dB(s); % Normalised to own peak

    % Principal cuts 
    fig = figure('Visible', vis, 'Name', sprintf('Cuts - steer(%g,%g)', th0, ph0), 'Position', [100 100 1000 700]);

    nCuts = numel(cut_planes);
    nCols = ceil(sqrt(nCuts));
    nRows = ceil(nCuts/nCols);

    for c = 1:nCuts
        phi_c = cut_planes(c);

        % Grid columns for the plane (phi_c) and its opposite (phi_c + 180)
        i1 = find(abs(phi_fine - mod(phi_c,     360)) < 1e-6, 1);
        i2 = find(abs(phi_fine - mod(phi_c+180, 360)) < 1e-6, 1);

        % theta < 0 uses phi_c + 180
        cut = [flipud(D(2:end, i2)); D(:, i1)];

        subplot(nRows, nCols, c);
        plot(ang, cut, 'LineWidth', 1.6);
        grid on; hold on;
        xlim([-90 90]); ylim(YLIM_DB);
        xlabel('\theta [deg]  (negative = \phi+180)');
        ylabel('Normalized |E| [dB]');
        title(sprintf('\\phi = %g^\\circ plane', phi_c));

        % Mark the intended beam direction if it lies in this plane
        dphi = mod(ph0 - phi_c, 360);
        if th0 == 0
            x0 = 0;
        elseif dphi < BEAM_TOL || dphi > 360 - BEAM_TOL
            x0 = th0;
        elseif abs(dphi - 180) < BEAM_TOL
            x0 = -th0;
        else
            x0 = NaN;
        end
        if ~isnan(x0)
            xline(x0, 'r:', 'LineWidth', 1.2);
        end
    end

    sgtitle(sprintf(['%dx%d array, AF x EEP, steering (\\theta_0=%g, \\phi_0=%g)   [peak %.1f dB rel. broadside]'], Nx, Ny, th0, ph0, scan_loss(s)));

    saveas(fig, fullfile(out_dir, sprintf('cuts_theta%g_phi%g.png', th0, ph0)));
    if ~SHOW_FIGS, close(fig); end

    % Theta-phi map 
    if PLOT_MAPS
        fig = figure('Visible', vis, 'Name', sprintf('Map - steer(%g,%g)', th0, ph0));

        imagesc(phi_fine, theta_fine, D);
        axis xy; colormap(jet);
        cb = colorbar;
        ylabel(cb, 'Normalized |E| [dB]');
        clim([-40 0]);

        xlabel('\phi [deg]');
        ylabel('\theta [deg]');
        title(sprintf('Steering (\\theta_0=%g, \\phi_0=%g)', th0, ph0));

        saveas(fig, fullfile(out_dir, sprintf('map_theta%g_phi%g.png', th0, ph0)));
        if ~SHOW_FIGS, close(fig); end
    end
end

fprintf('\nDone. Figures saved to "%s".\n', out_dir);


%% Local functions
% Read a CST far-field text export onto a regular grid.
function EEP = read_cst_farfield(filename, theta_grid, phi_grid, threshold)

    % Read file 
    fid = fopen(filename, 'r');
    if fid == -1
        error('Could not open far-field file: %s', filename);
    end

    C = textscan(fid, '%f%f%f%f%f%f%f%f', 'HeaderLines', 2, 'CollectOutput', false);
    fclose(fid);

    theta       = C{1};
    phi         = C{2};
    absE_dB     = C{3};
    absCross_dB = C{4};
    phaseCross  = C{5};
    absCopol_dB = C{6};
    phaseCopol  = C{7};

    % Convert CST folded angles to physical angles 
    theta_phys = abs(theta);
    phi_phys   = mod(phi + 180*(theta < 0), 360);

    % Round to avoid floating-point mismatches when matching to the grid
    tg = round(theta_grid*1000)/1000;
    pg = round(phi_grid*1000)/1000;

    theta_phys = round(theta_phys*1000)/1000;
    phi_phys   = round(phi_phys*1000)/1000;

    % Preallocate output grids 
    nT = numel(theta_grid);
    nP = numel(phi_grid);

    Eco_lin    = nan(nT,nP);
    Ecross_lin = nan(nT,nP);
    EtotdB     = nan(nT,nP);
    valid      = false(nT,nP);

    % Complex fields from magnitude [dB] and phase [deg] 
    Eco_complex    = 10.^(absCopol_dB/20) .* exp(1i*deg2rad(phaseCopol));
    Ecross_complex = 10.^(absCross_dB/20) .* exp(1i*deg2rad(phaseCross));

    % Place each file sample on the (theta, phi) grid 
    for n = 1:numel(theta_phys)
        it = find(abs(tg - theta_phys(n)) < 1e-6, 1);
        ip = find(abs(pg - phi_phys(n))   < 1e-6, 1);

        % Skip samples that do not lie on the evaluation grid
        if isempty(it) || isempty(ip), continue; end

        Eco_lin(it,ip)    = Eco_complex(n);
        Ecross_lin(it,ip) = Ecross_complex(n);
        EtotdB(it,ip)     = absE_dB(n);
        valid(it,ip)      = absE_dB(n) > threshold;
    end

    % Pack output 
    EEP.Eco_lin    = Eco_lin;
    EEP.Ecross_lin = Ecross_lin;
    EEP.EtotdB     = EtotdB;
    EEP.valid      = valid;
end

% Array factor of a planar array with amplitude weights w_amp.
function AF = array_factor(TH, PH, ex, ey, w_amp, k0, th0, ph0, steer_sign)

    % Direction cosines of the observation and steering directions
    u  = sind(TH).*cosd(PH);
    v  = sind(TH).*sind(PH);
    u0 = sind(th0)*cosd(ph0);
    v0 = sind(th0)*sind(ph0);

    % Coherent sum over all elements
    AF = zeros(size(TH));
    for n = 1:numel(ex)
        w  = w_amp(n) * exp(steer_sign*1i*k0*(ex(n)*u0 + ey(n)*v0));
        AF = AF + w * exp(-steer_sign*1i*k0*(ex(n)*u + ey(n)*v));
    end
end