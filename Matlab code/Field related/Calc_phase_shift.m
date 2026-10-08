%  Progressive phase shift / element excitation phases for a planar array.
%
%  beta_x = -k*dx*sin(theta0)*cos(phi0)
%  beta_y = -k*dy*sin(theta0)*sin(phi0)
%  Phi(m,n) = m*beta_x + n*beta_y,   m = 0..Nx-1 (x index), n = 0..Ny-1 (y index)
%  Element (0,0) is the phase reference.
%
%  Signed scan angles (theta0 < 0) are folded into theta >= 0, phi -> phi + 180.

clear; clc; close all;

%% Global parameters
f  = 15e9;          % operating frequency [Hz]
dx = 11e-3;         % center-to-center pitch along x [m]  
dy = 11e-3;         % center-to-center pitch along y [m]  
Nx = 2;             % elements along x (can be changed to any number)
Ny = 2;             % elements along y (can be changed to any number)

c      = 299792458;
lambda = c/f;

%% Single scan angle
theta0 = 0;        % scan angle [deg]
phi0   = 0;       % azimuth of the scan plane [deg]

[Phi, bx, by] = progPhase(theta0, phi0, f, dx, dy, Nx, Ny);

fprintf('f = %.3f GHz   lambda = %.2f mm   dx = %.3f lambda   dy = %.3f lambda\n', f/1e9, lambda*1e3, dx/lambda, dy/lambda);
fprintf('Scan (theta,phi) = (%g, %g) deg\n', theta0, phi0);
fprintf('beta_x = %+8.3f deg   beta_y = %+8.3f deg\n\n', bx, by);

fprintf('Element phases [deg], rows = m (x index), cols = n (y index):\n');
for m = 1:Nx
    fprintf('   ');
    fprintf('%8.2f', Phi(m,:));
    fprintf('\n');
end

%% Grating-lobe check (worst case over the sweep, theta up to 90 deg)
theta_gl_x = asind(min(1, lambda/dx - 1));
theta_gl_y = asind(min(1, lambda/dy - 1));
if dx/lambda > 0.5 || dy/lambda > 0.5
    fprintf(['\nWARNING: pitch > 0.5 lambda. Grating lobes enter visible space for ' ...
             'scan angles above ~%.1f deg (x) / ~%.1f deg (y).\n'], theta_gl_x, theta_gl_y);
end

%% Sweep: theta = 0..90 deg (1 deg steps), phi = 0, 90, 180, 270 deg
theta_list = 0:1:90;
phi_list   = [0 90 180 270];

% Order: for each phi, all thetas (swap the ndgrid arguments for theta-first order)
[TH, PH] = ndgrid(theta_list, phi_list);
TH = TH(:);  PH = PH(:);

% Theta = 0 is identical for every phi (all zeros); keep only phi = 0 there
dropRedundant = false;
if dropRedundant
    keep = ~(TH == 0 & PH ~= 0);
    TH = TH(keep);  PH = PH(keep);
end

nRows = numel(TH);
nEl   = Nx*Ny;
tbl   = zeros(nRows, nEl);
for i = 1:nRows
    P = progPhase(TH(i), PH(i), f, dx, dy, Nx, Ny);
    tbl(i,:) = reshape(P.', 1, []);     % order: (0,0),(0,1),...,(0,Ny-1),(1,0),...
end

%% Write txt table
outFile = 'scan_phases_theta0-90_phi0-90-180-270.txt';
fid = fopen(outFile, 'w');
assert(fid > 0, 'Could not open %s for writing.', outFile);

fprintf(fid, '%% f = %.3f GHz, lambda = %.3f mm, dx = %.3f mm, dy = %.3f mm, array = %dx%d\n', f/1e9, lambda*1e3, dx*1e3, dy*1e3, Nx, Ny);
fprintf(fid, '%% Phases in degrees (0..360), reference = element (0,0). Element (m,n): m = x index, n = y index.\n');

% header
fprintf(fid, '%-18s', 'Scan dir (th,ph)');
for m = 0:Nx-1
    for n = 0:Ny-1
        fprintf(fid, ' | %-8s', sprintf('el %d,%d', m, n));
    end
end
fprintf(fid, '\n');
fprintf(fid, '%s\n', repmat('-', 1, 18 + nEl*11));

% rows
for i = 1:nRows
    fprintf(fid, '%-18s', sprintf('(%d,%d)', TH(i), PH(i)));
    fprintf(fid, ' | %8.2f', tbl(i,:));
    fprintf(fid, '\n');
end
fclose(fid);
fprintf('\nSweep written to %s (%d rows, %d phase columns).\n', outFile, nRows, nEl);

%% Local function
function [Phi, beta_x_deg, beta_y_deg] = progPhase(theta_deg, phi_deg, f, dx, dy, Nx, Ny)
    c = 299792458;
    k = 2*pi*f/c;

    % fold a signed theta into the physical convention
    if theta_deg < 0
        theta_deg = -theta_deg;
        phi_deg   = phi_deg + 180;
    end

    th = deg2rad(theta_deg);
    ph = deg2rad(phi_deg);

    beta_x = -k*dx*sin(th)*cos(ph);     % [rad]
    beta_y = -k*dy*sin(th)*sin(ph);     % [rad]

    [m, n] = ndgrid(0:Nx-1, 0:Ny-1);
    Phi = rad2deg(m*beta_x + n*beta_y);

    % round off floating-point noise (e.g. cos(90 deg) = 6e-17) before wrapping,
    % so values like -1e-14 become 0 instead of 360
    Phi = mod(round(Phi, 6), 360);      % CST wants 0..360; 

    beta_x_deg = rad2deg(beta_x);
    beta_y_deg = rad2deg(beta_y);
end