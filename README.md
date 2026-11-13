# VSH-Project: Vector Spherical Harmonic Analysis of Polarimetric Phased Array Scanning
Code and data repository for the VSH project.

When using the Matlab code, make sure all files and subfolders are on the Matlab path. Furthermore, individual scripts should be run from the project's root directory, which contains all relevant folders and dependencies.
<img width="1037" height="100" alt="Path" src="https://github.com/user-attachments/assets/be21031c-5649-4bc9-9e41-0dfcf8691b80" />

## Repository structure
The repository is structured into three main branches: CST Files, Matlab code and Measurements.

### CST Files
Folder containing all files created in/ produced by/ relevant to CST. This branch includes subfolders:
* Measurements: Simulated near- & far-field scans for the 2x2 array and broadside scans of the 4x4 array. The monitor settings are also included.
* Models: Patch array models for various size configurations, created in CST.
* Patterns: Some broadside scans for two patch array configurations.

### Matlab code
Folder containing all Matlab code, it includes subfolders: Field related and SWE related.

#### Field related
Three scripts are located inside this folder:
* AF16x16.m: Uses the analytical array factor (see report section 2: CST simulations) to calculate the theoretical far-field of the 16x16 PHARA tile.
* AFvFullWave.m: Compares the 2x2 array far-fields from CST full-wave simulations with the theoretical far-fields from analytical array factor.
* Calc_phase_shift.m: Calculates required excitations for a chosen planar array, using the theory explained in section 2.1.2 of the report.

#### SWE related
All SWE/VSH related code is contained in this folder. The folder divides into two subfolders: Main (functions) and Scripts.

##### Main (functions)
Folder containing the SWE/VSH machinery functions. It is divided as:
* Core (evalSWE.m, farFieldSWE.m, fitSWE.m, legendreNorm.m, loadNearField.m, swfModes.m): Containing the main functions relevant to the SWE/VSH machinery, based on the work of J. Hanssen (source [2] in the report), as explained in section 3 of the report.
* Legacy VSH (dLegendre_dx.m, forwardVSH, sphHarmDeriv.m, sphHarmDeriv.m, sphHarmConj.m, vshFromSWE.m): Containing more functions relevant to the SWE/ VSH machinery, some files based on the repository of T. Dash (source [7] in the report).

##### Scripts   


### Measurements
Folder containing physically measured field data. This branch includes subfolders:
* 8x8 measurements: Measured near-field data of an 8x8 array (one patch active at a time), constructed of patches similar to those used in the PHARA tile. This data is used for validation of the theoretical kernel method in the Validation8x8Elements.m file.
* PHARA Scanning: Measured near-field scans of the PHARA tile. Used in the Kernel_GP.m file. 
