# VSH-Project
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



### Measurements
Folder containing physically measured field data. This branch includes subfolders:
* 8x8 measurements: Measured near-field data of an 8x8 array (one patch active at a time), constructed of patches similar to those used in the PHARA tile. This data is used for validation of the theoretical kernel method in the Validation8x8Elements.m file.
* PHARA Scanning: Measured near-field scans of the PHARA tile. Used in the Kernel_GP.m file. 
