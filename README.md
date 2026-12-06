# ClimaSeaIce.jl

[![Stable documentation](https://img.shields.io/badge/docs-stable-blue.svg)](https://clima.github.io/ClimaSeaIceDocumentation/stable/)
[![Development documentation](https://img.shields.io/badge/docs-dev-orange.svg)](https://clima.github.io/ClimaSeaIceDocumentation/dev/)
[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.16143708.svg)](https://doi.org/10.5281/zenodo.16143708)
[![codecov](https://codecov.io/gh/CliMA/ClimaSeaIce.jl/graph/badge.svg?token=3Smw4jVzZG)](https://codecov.io/gh/CliMA/ClimaSeaIce.jl)
[![Aqua](https://juliatesting.github.io/Aqua.jl/dev/assets/badge.svg)](https://github.com/JuliaTesting/Aqua.jl)

ClimaSeaIce.jl is Julia software for simulating the freezing, melting, and motion of sea ice on CPUs and GPUs.
It is built on [Oceananigans.jl](https://github.com/CliMA/Oceananigans.jl), runs standalone, and provides the sea-ice
component of the coupled Earth system models in [NumericalEarth.jl](https://github.com/NumericalEarth/NumericalEarth.jl).

The [documentation](https://clima.github.io/ClimaSeaIceDocumentation/stable/) describes the physics and numerics,
walks through the examples, and lists the API.

## Features

**Thermodynamics**

- Zero-layer slab thermodynamics: the top surface temperature comes from a surface heat balance capped at melting, or
  is prescribed, and the base is held at the ice–ocean freezing point.
- An optional snow layer with snowfall, conducting in series with the ice.
- Temperature-dependent latent heat and a salinity-dependent liquidus.
- Sub-grid thickness distributions (uniform or gamma) that enhance conduction through thin ice.
- User-defined surface and basal heat fluxes, including radiative emission.

**Dynamics**

- Sea-ice momentum with an explicit solver or a subcycled split-explicit solver.
- Viscous and elasto-visco-plastic (EVP) rheologies.
- Free drift, landfast ice from basal stress on grounded keels, Coriolis, and ocean and atmosphere stresses.
- Free-slip and no-slip lateral boundary conditions.

**Transport and time stepping**

- Advection of thickness, concentration, and tracers with Oceananigans schemes or incremental remapping.
- Third-order split Runge–Kutta (default) or forward Euler time stepping.

**Grids and architectures**

- Rectilinear, latitude–longitude, and tripolar grids, with immersed boundaries for coastlines.
- CPUs, GPUs, and distributed (MPI) simulations.
- Oceananigans output writers and checkpointing.

**Not yet available**

- Layered thermodynamics that resolve the vertical temperature profile; this is in development in
  [#141](https://github.com/CliMA/ClimaSeaIce.jl/pull/141).
- Multiple thickness categories: each grid cell carries one mean thickness and one concentration.
- Mechanical redistribution (ridging): concentration is capped at 1 and the excess folds into thickness.
- Melt ponds.

## Installation

```julia
using Pkg
Pkg.add("ClimaSeaIce")
```

## Quick start

Grow ice under a surface held at -10 °C for a month:

```julia
using Oceananigans
using Oceananigans.Units
using ClimaSeaIce

grid = RectilinearGrid(size=(), topology=(Flat, Flat, Flat))
ice_thermodynamics = SlabThermodynamics(grid; top_heat_boundary_condition = PrescribedTemperature(-10))
model = SeaIceModel(grid; ice_thermodynamics)
set!(model, h=0.1, ℵ=1)

simulation = Simulation(model, Δt=1hour, stop_time=30days)
run!(simulation)
```

The [examples](https://clima.github.io/ClimaSeaIceDocumentation/stable/literated/freezing_bucket/) go on to sea ice
advected by an anticyclone, landfast ice, and an Arctic seasonal cycle.

## Citing

If you use ClimaSeaIce.jl in research, teaching, or derived software, please cite it through Zenodo; the DOI always
resolves to the latest release:

> Silvestri, S. et al. *CliMA/ClimaSeaIce.jl*. Zenodo. <https://doi.org/10.5281/zenodo.16143708>
