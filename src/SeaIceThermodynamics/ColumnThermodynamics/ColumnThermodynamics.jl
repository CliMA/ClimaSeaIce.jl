using Oceananigans: prognostic_state, prognostic_fields, restore_prognostic_state!
using KernelAbstractions: @kernel, @index
using Oceananigans.Architectures: architecture
using Oceananigans.BoundaryConditions: fill_halo_regions!
using Oceananigans.Fields: CenterField, ZFaceField, ZeroField, interior, set!
using Oceananigans.ImmersedBoundaries: immersed_cell
using Oceananigans.Grids: ZDirection, rnode, znode
using Oceananigans.Operators: Δzᶜᶜᶜ, Δzᶜᶜᶠ, σ⁻, σⁿ
using Oceananigans.Solvers: BatchedTridiagonalSolver, solve!
using Oceananigans.TimeSteppers: SplitRungeKuttaTimeStepper
using Oceananigans.Utils: launch!

# Enthalpy/temperature/salinity relations and the moving two-interface vertical coordinate.
include("column_energy_relations.jl")
include("sea_ice_vertical_discretization.jl")

# Closures and the `ColumnEnergyThermodynamics` type, its fields, constructors, and presets.
include("column_parameterizations.jl")
include("column_energy_thermodynamics.jl")

# Per-step diagnostics, transport coefficients, and boundary-flux contributions to the solves.
include("column_diagnostics.jl")
include("column_boundary_fluxes.jl")

# Implicit energy/salinity tridiagonal solves and the moving-grid volume update.
include("column_solvers.jl")
include("column_volume_update.jl")

# Coupled time stepping.
include("column_time_stepping.jl")
