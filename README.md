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
Three Matlab scripts are located inside this folder:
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
Folder containing Matlab scripts that use SWE/VSH machinery for a multitude of results, all of which are discussed in the report. The folder contains subfolders: Analysis, Kernel function and Reconstruction.

###### Analysis
Three Matlab scripts are located in this folder:
* Errorheatmaps.m: Tests the SWE/VSH reconstruction accuracy, at different scan angles, for a number of error metrics, as discussed in section 3.3.2 of the report.
* ModeTriangles.m: Produces modal triangle diagrams showing how power and phase is divided/ changes among modal coefficients for different azimuth/ elevation combinations, as shown in section 3.3.3 in the report.
* QuadratureSWE.m: Tests the regularized least squares spherical coefficient retrieval used in the SWE/VSH machinery against quadrature sampling as an alternative, as discussed in section 3.3.4 of the report.

###### Kernel function
Folder contains the subfolder TheoreticalKernel, which has content:
* TheoryKernel16x16.m: Uses the extrapolation method, discussed in section 4.3 of the report, to construct a theoretical kernel for a 16x16 array. After kernel construction, near- and far-field reconstructions are made at different scan angles, the far-fields are compared to the AFxEEP approximation. The results are discussed in section 4.3.2 of the report.
* TheoryKernel4x4.m:  Uses the extrapolation method, discussed in section 4.3 of the report, to construct a theoretical kernel for a 2x2 array. After kernel construction, the kernel and near-field reconstructions are compared to the those of the measured kernel as a method validation. The results are discussed in section 4.3.1 of the report
* Validation8x8Elements.m: Compares the element near-fields of the 4x4 array used for the extrapolation method of section 4.3 with the element near-fields of a measured 8x8 array as an accuracy assessment. The results are discussed in appendix A.3.1 of the report.

Other files located in this folder are:
* GP_Kernel.m: Produces a GP refined kernel based on the measured near-field data of the PHARA tile. The kernel is then used to produce near- and far-field reconstructions and compares these to the true measured data. The theory and the results are discussed in section 5 of the report.
* Kernel.m: Produces a kernel for the 2x2 array, based on the CST simulations. The kernel is then used to produce near-field reconstructions using two reconstruction methods. The methods are tested in interpolation and extrapolation in different ways. The theory and the results are discussed in section 4.1-4.2 of the report.

###### Reconstruction
Two Matlab scripts are located in this folder:
* NF2FF.m: Uses SWE/VSH machinery to transform near-field to far-field and compares the results to original CST data and a simple planar transformation, as discussed in section 3.3.5-3.3.6 in the report.
* Nearfieldplots.m: Plots the reconstructed near-field using the SWE/VSH machinery, as discussed in section 3.3.1 of the report.

### Measurements
Folder containing physically measured field data. This branch includes subfolders:
* 8x8 measurements: Measured near-field data of an 8x8 array (one patch active at a time), constructed of patches similar to those used in the PHARA tile. This data is used for validation of the theoretical kernel method in the Validation8x8Elements.m file.
* PHARA Scanning: Measured near-field scans of the PHARA tile. Used in the Kernel_GP.m file. 
