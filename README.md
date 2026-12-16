# Standalone MPI Cubed-Sphere Diffusion Solver

A self-contained Fortran 90/MPI solver for implicit diffusion on a three-dimensional cubed-sphere shell. Six MPI ranks own the six equiangular patches, exchange angular ghost cells, and solve each backward Euler timestep with nonlinear Full Approximation Scheme (FAS) multigrid.

## Project origin and status

This solver was developed from work undertaken for the author’s master’s thesis.


> Datta, Bodhisatwa, et al. *Development, Testing, and Assessment of a 3D Diffusion Solver in Cubed-Sphere Coordinates*. 2026. KU Leuven, Faculteit Wetenschappen.  
> **[Master’s thesis](https://lib.is/lbsn9994932421901471/representation?libis=11:1:1&lang=en)**


This directory is the cleaned standalone MPI implementation. It also retains older runnable development versions. These versions are kept for reproducibility and comparison.

The conservative nonlinear diffusion solver and optional limiter infrastructure are implemented. Full physically coupled FLD is still in progress: the final application specific opacity, density, radiation coupling, boundary conditions, and physical validation are not yet complete.

## Project origin and status

This solver was developed from work undertaken for the author’s master’s thesis (supervised by Nicolas Moens):

> Datta, Bodhisatwa. *Development, Testing, and Assessment of a 3D Diffusion Solver in Cubed-Sphere Coordinates*. 2026. KU Leuven, Faculteit Wetenschappen.  
> **[Master’s thesis](https://lib.is/lbsn9994932421901471/representation?libis=11:1:1&lang=en)**

This directory is the cleaned standalone MPI implementation. It also retains older runnable development versions. These versions are kept for reproducibility and comparison.

The conservative nonlinear diffusion solver and optional limiter infrastructure are implemented. Full physically coupled FLD is still in progress: the final application specific opacity, density, radiation coupling, boundary conditions, and physical validation are not yet complete.


## Mathematical problem

The code advances

```math
\frac{\partial u}{\partial t}=\nabla\cdot\left(D_{\mathrm{eff}}\nabla u\right)
```

with backward Euler:

```math
N(u^{n+1}) \equiv u^{n+1}-\Delta t\,\nabla\cdot\left(D_{\mathrm{eff}}(u^{n+1})\nabla u^{n+1}\right)=u^n.
```

The default `flux` operator is face based and conservative. A centered `product_rule` implementation is retained for comparison. Both reduce to constant coefficient diffusion when `diffusion_coefficient` is constant and the limiter is disabled.

## Requirements

- A Fortran compiler with Fortran 2008 support
- MPI with the `mpi_f08` module (`mpif90` and `mpirun`)
- GNU Make
- ParaView is optional for visualization

The supplied Makefile has been tested with GNU Fortran and Open MPI under WSL.

## Quick start

From this directory:

```bash
make
make run
```

`make run` launches exactly six ranks:

```bash
mpirun --oversubscribe -np 6 ./standalone_diffusion
```

Use `make clean` to remove compiler products and the executable. Simulation parameters are read at runtime, so editing `input.nml` does not require recompilation.

## Configuration

The example [`input.nml`](input.nml) documents every parameter group. The principal controls are:

| Parameter | Meaning |
|---|---|
| `grid_power` | Total points per direction are `2**grid_power+1`; two are ghosts |
| `n_steps`, `dt` | Number and size of backward-Euler timesteps |
| `tolerance`, `max_cycles` | Global residual stopping criteria |
| `cycle_type` | `V`, `F`, or `W` nonlinear multigrid cycle |
| `operator_form` | Conservative `flux` or centered `product_rule` |
| `diffusion_coefficient` | Constant value used to initialize the coefficient array |
| `rho_bound` | Dirichlet value in the inner and outer radial ghost planes |
| `initial_condition` | `single_gaussian` or symmetric `six_gaussians` |
| `use_flux_limiter` | Enable the optional Levermore-Pomraning limiter |
| `output_every` | VTK output interval in timesteps |

The numerical kernels accept `diff_coef(:,:,:)` as an array. The sample driver initializes it to a constant; spatially varying test coefficients can be defined in the initialization section of `main.f90` without changing the operator.

## Parallel layout

Rank `q` owns patch `q+1`, with patch normals ordered as `+x`, `+z`, `-x`, `-z`, `+y`, and `-y`. Angular ghost centers are mapped to Cartesian coordinates, assigned to the neighboring patch, transformed into that patch local coordinates, and bilinearly interpolated from gathered edge bands. The same exchange callback is used on every FAS level.

Radial boundaries are physical Dirichlet boundaries. Angular patch interfaces are internal and are never treated as physical boundaries.

## Output

Each rank writes one legacy VTK structured grid per output step:

```text
output/patch1_0000.vtk
...
output/patch6_0005.vtk
```

Open the six patch files for one timestep together in ParaView, click **Apply**, and select `u` from the coloring menu. The `D` scalar array contains the diffusion coefficient. Output files are replaced on rerun, preventing stale cell counts.

## Source layout

- `standalone_parameters.f90`: validated namelist configuration and MPI ownership state
- `patch_communication.f90`: coordinate transforms, patch ownership, interpolation, and ghost exchange
- `diffusion_kernels.f90`: implicit operator, conservative fluxes, smoother, residual, and optional limiter
- `fas_multigrid.f90`: nonlinear V-, F-, and W-cycle hierarchy
- `main.f90`: grid construction, initial data, timestepping, convergence control, and VTK output

## Current scope

The baseline test uses a constant coefficient and radial Dirichlet boundaries. The limiter is optional and disabled by default. A production radiation-hydrodynamics application should replace the current dimensionless limiter argument with one built from its physical opacity and density model.
