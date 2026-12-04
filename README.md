# Matlab

A MATLAB-based computational fluid dynamics (CFD) repository focused on convergent-divergent (C-D) nozzle flows, isentropic relations, Lagrange interpolation, and external flow phenomena such as oblique shocks and Prandtl-Meyer expansion fans solved via the Newton-Raphson root-finding method.

## Project Structure

- `CD_Nozzle_Main.m` - Main script for fundamental C-D nozzle geometry, area interpolation, and isentropic Mach distribution calculations.
- `Main_CD_RK4_Interp.m` - Advanced C-D nozzle solver integrating Newton-Raphson iterations with central difference derivative approximations and thermodynamics extraction.
- `exhaust.m` - Simulation script modeling internal nozzle flow coupled with an external under-expanded plume expansion fan.
- `oblique.m` - Script modeling internal flow paired with an external over-expanded flow producing an oblique shock wave.
- `RHS.m` - Right-hand side evaluation function for flux and source terms in conservation-form fluid equations.
- `lagrange_interp.m` - Custom Lagrange interpolation utility function used for nozzle shape profile definitions.
- `*.png` & `*.PNG` - Generated visualization plots, flow fields, pressure distributions, and convergence maps.
- `*.pdf` - Project documentation and assignment guidelines.

## Tech Stack

- **Language:** MATLAB
- **Numerical Methods:** Newton-Raphson root-finding, Central Difference approximations, Lagrange Interpolation
- **Domain:** Computational Fluid Dynamics (CFD), Isentropic Gas Dynamics, Compressible Flow

## Getting Started

### Prerequisites
- MATLAB (installed with standard math/plotting toolboxes)

### Running the Scripts
Open MATLAB, navigate to the repository directory, and run any of the primary execution scripts from the command window or editor:

```matlab
% Run basic C-D nozzle flow simulation
CD_Nozzle_Main

% Run advanced C-D nozzle flow with thermodynamics output
Main_CD_RK4_Interp

% Run nozzle exhaust expansion fan simulation
exhaust

% Run nozzle oblique shock wave simulation
oblique
```
