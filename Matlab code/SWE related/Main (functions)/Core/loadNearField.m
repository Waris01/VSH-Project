% Read a CST Cartesian near-field export in spherical coordinates.
% Reads the file, re-centres on origin_mm, and converts position and
% field components to spherical coordinates.
%
% Inputs:
%   file      - CST text export: 2 header lines, then 9 columns
%               x y z Re/Im(Ex) Re/Im(Ey) Re/Im(Ez)    [mm, V/m]
%   origin_mm - [x y z] centre of the SMALLEST SPHERE ENCLOSING THE
%               ANTENNA (not (0,0,0))                  [mm]
% Outputs:
%   r        - radius from origin_mm                   [m]
%   th, ph   - polar / azimuth angle                   [rad]
%   Er,Et,Ep - complex spherical field components      [V/m]
%   xyz      - re-centred Cartesian positions          [mm]
% Notes:
%   Points with zero field (outside the exported volume) are not removed.
% Requires/ required by: fitSWE, swfModes

function [r, th, ph, Er, Et, Ep, xyz] = loadNearField(file, origin_mm)
fid = fopen(file,'r'); fgetl(fid); fgetl(fid);
raw = fscanf(fid,'%f',[9 Inf]).'; fclose(fid);
xyz = raw(:,1:3) - origin_mm(:).'; % mm, re-centred

E   = [raw(:,4)+1i*raw(:,5), raw(:,6)+1i*raw(:,7), raw(:,8)+1i*raw(:,9)];

x = xyz(:,1); 
y = xyz(:,2); 
z = xyz(:,3);

rr = sqrt(x.^2+y.^2+z.^2);  
th = acos(z./rr);  
ph = atan2(y,x);

st=sin(th); 
ct=cos(th); 
sp=sin(ph); 
cp=cos(ph);

Er =  st.*cp.*E(:,1)+st.*sp.*E(:,2)+ct.*E(:,3);
Et =  ct.*cp.*E(:,1)+ct.*sp.*E(:,2)-st.*E(:,3);
Ep = -sp.*E(:,1)+cp.*E(:,2);
r = rr*1e-3; % mm -> m
end
