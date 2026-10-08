% Compare an ideal "array factor x embedded element pattern" (AF x EEP)
% model with full-wave 2x2 array results exported from CST.
%
% Workflow:
%   1. Load the single embedded element pattern (EEP) from CST.
%   2. For every full-wave far-field file, parse the steering angle from the
%      file name, build the ideal AF, and multiply it with the EEP.
%   3. Compute the deviation (model - full-wave) in dB, plus RMSE / max error.
%   4. Plot deviation maps and pattern cuts for the selected steering angles.
%
% CST exports "folded" angles (theta can be negative). These are converted
% to a physical grid: theta = 0:180 deg, phi = 0:355 deg.
%
% Requirements:
%   - FF_single.txt must be in the current directory or on the Matlab path.
%   - Full-wave files live in the folder 'farfield' and must contain the
%     steering angle in the name as "(theta0,phi0)", e.g. "(30,90).txt"

clear; clc; close all;

%% Global parameters
f0         = 15e9;            % Operating frequency [Hz]
c0         = 299792458;       % Speed of light [m/s]
d_spacing  = 11e-3;           % Element spacing [m]
STEER_SIGN = -1;              % Sign convention of the steering phase

% Data handling 
NODATA_THRESHOLD_DB = -100;    % Values <= this are treated as "no data"
eep_file    = 'FF_single.txt'; % Embedded element pattern file
meas_folder = 'farfield';      % Folder with full-wave array results
meas_ext    = '*.txt';         % File pattern for full-wave results

% Plot settings 
cut_phis = [0 90 180 270];             % phi cuts for pattern overlays [deg]
out_dir  = 'AFxEEP_vs_measured_plots'; % Output folder for saved figures

% Steering angles to plot (rows of [theta0 phi0]) 
theta0_list = [10 20 30 40 50];
phi0_list   = [0 90 270 360];
SELECTED_STEER = [0 0];                % Always include broadside

for tt = theta0_list
    for pp = phi0_list
        SELECTED_STEER(end+1,:) = [tt pp]; %#ok<SAGROW>
    end
end

SELECT_TOL = 0.5;   % Tolerance when matching steering angles [deg]

% Angular evaluation grid 
theta_grid = 0:5:180;
phi_grid   = 0:5:355;

%% Derived quantities

lambda0 = c0/f0;        % Wavelength [m]
k0      = 2*pi/lambda0; % Wavenumber [rad/m]

if ~exist(out_dir, 'dir')
    mkdir(out_dir);
end

% 2x2 array element positions, centred on the origin (in the xy-plane)
[ex, ey] = meshgrid([-d_spacing/2, d_spacing/2], [-d_spacing/2, d_spacing/2]);
ex = ex(:);
ey = ey(:);

%% Load data
% EEP
fprintf('Loading embedded element pattern: %s\n', eep_file);
EEP = read_cst_farfield(eep_file, theta_grid, phi_grid, NODATA_THRESHOLD_DB);

% Full-wave file list 
files = dir(fullfile(meas_folder, meas_ext));

if isempty(files)
    error('No measurement files found in "%s".', meas_folder);
end

% Parse steering angles from file names 
nFiles      = numel(files);
steer_theta = nan(nFiles,1);
steer_phi   = nan(nFiles,1);

for i = 1:nFiles
    [steer_theta(i), steer_phi(i)] = parse_steer_angle(files(i).name);
end

valid = ~isnan(steer_theta) & ~isnan(steer_phi);

if any(~valid)
    warning('Could not parse steering angles from %d file(s).', sum(~valid));
end

%% Model vs Full wave
results = struct('name',{}, 'theta0',{}, 'phi0',{}, ...
                 'Etot_model_dB',{}, 'Etot_meas_dB',{}, ...
                 'Deviation_dB',{}, 'RMSE',{}, 'MaxAbsErr',{});

for i = 1:nFiles
    if ~valid(i)
        continue;
    end

    th0 = steer_theta(i);
    ph0 = steer_phi(i);

    % Ideal model: AF x EEP (co- and cross-pol)
    AF = array_factor(theta_grid, phi_grid, ex, ey, k0, th0, ph0, STEER_SIGN);

    Eco_model    = EEP.Eco_lin    .* AF;
    Ecross_model = EEP.Ecross_lin .* AF;

    Etot_model_dB = 20*log10(sqrt(abs(Eco_model).^2 + abs(Ecross_model).^2) + eps);

    % Full-wave result 
    MEAS = read_cst_farfield(fullfile(meas_folder, files(i).name), theta_grid, phi_grid, NODATA_THRESHOLD_DB);

    Etot_meas_dB = MEAS.EtotdB;

    % Only compare where both datasets are valid 
    valid_mask = EEP.valid & MEAS.valid;

    Etot_model_dB(~valid_mask) = NaN;
    Etot_meas_dB(~valid_mask)  = NaN;

    % Deviation metrics 
    Deviation_dB = Etot_model_dB - Etot_meas_dB;

    k = numel(results) + 1;

    results(k).name          = files(i).name;
    results(k).theta0        = th0;
    results(k).phi0          = ph0;
    results(k).Etot_model_dB = Etot_model_dB;
    results(k).Etot_meas_dB  = Etot_meas_dB;
    results(k).Deviation_dB  = Deviation_dB;
    results(k).RMSE          = sqrt(mean(Deviation_dB(:).^2, 'omitnan'));
    results(k).MaxAbsErr     = max(abs(Deviation_dB(:)), [], 'omitnan');

    fprintf('%-20s steer=(%6.1f,%6.1f)  RMSE=%.2f dB  max|err|=%.2f dB\n', files(i).name, th0, ph0, results(k).RMSE, results(k).MaxAbsErr);
end

if isempty(results)
    error('No measurement files could be matched to a steering angle.');
end

%% Summary

fprintf('\n===== Summary =====\n');

for k = 1:numel(results)
    fprintf('theta0=%6.1f  phi0=%6.1f  RMSE=%6.2f dB  max|err|=%6.2f dB\n', ...
        results(k).theta0, results(k).phi0, ...
        results(k).RMSE, results(k).MaxAbsErr);
end

%% Select results to plot
if isempty(SELECTED_STEER)
    % No selection given -> plot everything
    plot_idx = 1:numel(results);
else
    plot_idx = [];

    for k = 1:numel(results)
        match = abs(SELECTED_STEER(:,1) - results(k).theta0) < SELECT_TOL & ...
                abs(SELECTED_STEER(:,2) - results(k).phi0)   < SELECT_TOL;

        if any(match)
            plot_idx(end+1) = k; %#ok<AGROW>
        end
    end

    if isempty(plot_idx)
        warning('No selected steering angles matched. Plotting all results.');
        plot_idx = 1:numel(results);
    end
end

%% Deviation maps
for k = plot_idx
    fig = figure('Name', sprintf('Deviation - steer(%g,%g)', ...
        results(k).theta0, results(k).phi0));

    D = results(k).Deviation_dB;

    % NaN pixels are made transparent and shown in grey
    imagesc(phi_grid, theta_grid, D, 'AlphaData', ~isnan(D));
    set(gca, 'Color', [0.75 0.75 0.75]);
    axis xy;
    colormap(jet);
    colorbar;

    cb = colorbar;
    ylabel(cb, 'Model - Measured [dB]');

    xlim([0 360]);
    ylim([0 90]);
    clim([-10 10]);

    xlabel('\phi [deg]');
    ylabel('\theta [deg]');

    title(sprintf('AF x EEP deviation, theta_0=%g, phi_0=%g (RMSE=%.2f dB)', results(k).theta0, results(k).phi0, results(k).RMSE));

    saveas(fig, fullfile(out_dir, sprintf('deviation_theta%g_phi%g.png', results(k).theta0, results(k).phi0)));
end

%% Pattern cut overlays
for k = plot_idx
    fig = figure('Name', sprintf('Cuts - steer(%g,%g)', results(k).theta0, results(k).phi0));

    % Subplot layout
    nCuts = numel(cut_phis);
    nCols = ceil(sqrt(nCuts));
    nRows = ceil(nCuts/nCols);

    for c = 1:nCuts
        % Find the phi column closest to the requested cut
        phi_c = mod(cut_phis(c), 360);
        [~, pidx] = min(abs(phi_grid - phi_c));

        subplot(nRows, nCols, c);

        model_cut = results(k).Etot_model_dB(:,pidx);
        meas_cut  = results(k).Etot_meas_dB(:,pidx);

        % Normalise each cut to its own peak
        model_cut = model_cut - max(model_cut, [], 'omitnan');
        meas_cut  = meas_cut  - max(meas_cut,  [], 'omitnan');

        plot(theta_grid, model_cut, '-',  'LineWidth', 1.6);
        hold on;
        plot(theta_grid, meas_cut,  '--', 'LineWidth', 1.6);

        grid on;
        xlim([0 90]);
        ylim([-40 0]);

        xlabel('theta [deg]');
        ylabel('Normalized |E| [dB]');
        title(sprintf('phi = %g', phi_grid(pidx)));

        legend('AF x EEP', 'Full-wave array', 'Location', 'southwest');
    end

    sgtitle(sprintf('Pattern cuts - steering (theta_0=%g, phi_0=%g)', results(k).theta0, results(k).phi0));

    saveas(fig, fullfile(out_dir, sprintf('cuts_theta%g_phi%g.png', results(k).theta0, results(k).phi0)));
end

fprintf('\nDone. Figures saved to "%s".\n', out_dir);


%% Functions
% Read a CST far-field text export onto a regular grid.
function EEP = read_cst_farfield(filename, theta_grid, phi_grid, threshold)
% Read a CST far-field text export onto a regular grid.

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
    Eco_complex = 10.^(absCopol_dB/20) .* exp(1i*deg2rad(phaseCopol));

    Ecross_complex = 10.^(absCross_dB/20) .* exp(1i*deg2rad(phaseCross));

    % Place each file sample on the (theta, phi) grid 
    for n = 1:numel(theta_phys)

        it = find(abs(tg - theta_phys(n)) < 1e-6, 1);
        ip = find(abs(pg - phi_phys(n))   < 1e-6, 1);

        % Skip samples that do not lie on the evaluation grid
        if isempty(it) || isempty(ip)
            continue;
        end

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

% Ideal array factor of a planar array with uniform amplitude.
function AF = array_factor(theta_grid, phi_grid, ex, ey, k0, th0, ph0, steer_sign)

    % Build 2-D angle grids with theta along rows, phi along columns
    [TH, PH] = meshgrid(theta_grid, phi_grid);
    TH = TH.';
    PH = PH.';

    % Steering phase per element (path difference toward (th0, ph0))
    steering_phase = ex*sind(th0)*cosd(ph0) + ey*sind(th0)*sind(ph0);

    w = exp(steer_sign*1i*k0*steering_phase);   % Element weights

    % Coherent sum over all elements
    AF = zeros(size(TH));

    for n = 1:numel(ex)
        element_phase = ex(n)*sind(TH).*cosd(PH) + ey(n)*sind(TH).*sind(PH);

        AF = AF + w(n)*exp(-steer_sign*1i*k0*element_phase);
    end
end

% Extract steering angles from a file name.
function [theta0, phi0] = parse_steer_angle(fname)

    theta0 = NaN;
    phi0   = NaN;

    tok = regexp(fname, '\((-?\d+\.?\d*)\s*,\s*(-?\d+\.?\d*)\)', 'tokens', 'once');

    if ~isempty(tok)
        theta0 = str2double(tok{1});
        phi0   = str2double(tok{2});
    end
end