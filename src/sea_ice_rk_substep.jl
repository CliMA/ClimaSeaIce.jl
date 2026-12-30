using Oceananigans.BoundaryConditions: step_boundary_conditions!
using Oceananigans.TimeSteppers: SplitRungeKuttaTimeStepper
using Oceananigans.Utils: kernel_time_step

using .SeaIceDynamics: time_step_momentum!
using .SeaIceThermodynamics: thermodynamic_time_step!

const RKSeaIceModel = SeaIceModel{<:Any, <:Any, <:Any, <:Any, <:SplitRungeKuttaTimeStepper}

Oceananigans.TimeSteppers.step_lagrangian_particles!(model::SeaIceModel, Δτ) = nothing

"""
    cache_current_fields!(model::RKSeaIceModel)

Cache the current prognostic fields (ice thickness `h`, ice concentration `ℵ`, and any additional
tracers) into the timestepper's `Ψ⁻` storage before performing a Runge--Kutta substep.

This function is called by Oceananigans' `SplitRungeKuttaTimeStepper` at the beginning
of each full time step to store the state `Uⁿ` that is needed for computing the
RK3 weighted average in the low-storage framework of [Silvestri et al. 2026](@cite SilvestriEtAl2026).

See also: `rk_substep!`, [`dynamic_time_step!`](@ref ClimaSeaIce.dynamic_time_step!).

References
==========

- Silvestri, S., Campin, J.-M., Wagner, G. L., Constantinou, N. C., Lee, X. K., and Ferrari, R. (2026). A
    low-storage Runge-Kutta framework for nonlinear free-surface ocean models. J. Adv. Model. Earth Sy. Submitted
    in April 2026. doi:10.22541/essoar.15002225/v1.
"""
Oceananigans.TimeSteppers.cache_current_fields!(model::RKSeaIceModel) = @apply_regionally cache_sea_ice_fields!(model)

function cache_sea_ice_fields!(model)
    previous_fields = model.timestepper.Ψ⁻
    model_fields = prognostic_fields(model)
    grid = model.grid
    arch = architecture(grid)

    for name in keys(model_fields)
        Ψ⁻ = previous_fields[name]
        Ψⁿ = model_fields[name]
        parent(Ψ⁻) .= parent(Ψⁿ)
    end

    return nothing
end

"""
    rk_substep!(model::RKSeaIceModel, Δτ, callbacks)

Perform a single Runge--Kutta substep for the sea-ice model, advancing the
state by `Δτ`.

The substep consists of three sequential operations:

1. **Dynamic step**: Compute advective tendencies and update ice thickness `h`
   and concentration `ℵ` via [`dynamic_time_step!`](@ref
   ClimaSeaIce.dynamic_time_step!), then step the exterior states of open boundaries.

2. **Thermodynamic step**: Apply column physics (melting/freezing) via
   `thermodynamic_time_step!`. This step is performed all at once since thermodynamics
   is local column physics.

3. **Momentum step**: Advance ice velocities using either an implicit or split-explicit
   scheme via `time_step_momentum!`.

This function is called by Oceananigans' `SplitRungeKuttaTimeStepper` for each of the
three RK3 substeps within a full time step, following the low-storage framework
of [Silvestri et al. 2026](@cite SilvestriEtAl2026).

Arguments
=========
- `model`: A `SeaIceModel` using `SplitRungeKuttaTimeStepper`.
- `Δτ`: The substep time increment (a fraction of the full time step `Δt`).
- `callbacks`: Callbacks to execute during the substep (currently unused).

See also: `cache_current_fields!`,
[`dynamic_time_step!`](@ref ClimaSeaIce.dynamic_time_step!).

References
==========

- Silvestri, S., Campin, J.-M., Wagner, G. L., Constantinou, N. C., Lee, X. K., and Ferrari, R. (2026). A low-storage Runge-Kutta framework for nonlinear free-surface ocean models. J. Adv. Model. Earth Sy. Submitted in April 2026. doi:10.22541/essoar.15002225/v1.
"""
function Oceananigans.TimeSteppers.rk_substep!(model::RKSeaIceModel, Δτ, callbacks)
    Δτ = kernel_time_step(architecture(model.grid), model.grid, Δτ)

    # Compute advective tendencies and update advected tracers
    compute_tendencies!(model, Δτ)

    # This is an implicit (or split-explicit) step to advance momentum.
    time_step_momentum!(model, model.dynamics, Δτ)

    @apply_regionally dynamic_time_step!(model, Δτ)
    @apply_regionally step_boundary_conditions!(prognostic_fields(model), model.clock, fields(model), Δτ)

    @apply_regionally thermodynamic_time_step!(model, model.ice_thermodynamics, model.snow_thermodynamics, Δτ)

    return nothing
end

"""
    dynamic_time_step!(model::RKSeaIceModel, Δt)

Update ice concentration `ℵ` and content `𝓋 = ℵ·h` using the advective tendencies
stored in `model.timestepper.Gⁿ` for a Runge--Kutta substep, then recover the
thickness `h = 𝓋/ℵ`.

Unlike the Forward Euler version, this method updates the state from the cached
previous state `Ψ⁻` (stored by `cache_current_fields!`) rather than from the
already-updated fields:

```math
\\begin{align*}
𝓋ⁿ⁺¹ = ℵⁿ hⁿ + Δt \\, Gⁿ_𝓋 \\\\
ℵⁿ⁺¹ = ℵⁿ + Δt \\, Gⁿ_ℵ
\\end{align*}
```

where ``hⁿ`` and ``ℵⁿ`` are retrieved from `model.timestepper.Ψ⁻`.

The kernel `_dynamic_step_tracers!` also handles:
- Clipping negative content and concentration values
- Recovering the thickness `h = 𝓋/ℵ`
- Ridging: when `ℵ > 1`, concentration is capped at 1 and thickness is adjusted to
  conserve ice content

Arguments
=========
- `model`: A `SeaIceModel` using `SplitRungeKuttaTimeStepper`, following the
           low-storage framework of [Silvestri et al. 2026](@cite SilvestriEtAl2026).
- `Δt`: The time increment for this substep.

See also: `rk_substep!`, `cache_current_fields!`.

References
==========

- Silvestri, S., Campin, J.-M., Wagner, G. L., Constantinou, N. C., Lee, X. K., and Ferrari, R. (2026). A low-storage Runge-Kutta framework for nonlinear free-surface ocean models. J. Adv. Model. Earth Sy. Submitted in April 2026. doi:10.22541/essoar.15002225/v1.
"""
function dynamic_time_step!(model::RKSeaIceModel, Δt)
    grid = model.grid
    arch = architecture(grid)

    h  = model.ice_thickness
    ℵ  = model.ice_concentration
    hⁿ = model.timestepper.Ψ⁻.h
    ℵⁿ = model.timestepper.Ψ⁻.ℵ

    hs  = model.snow_thickness
    hsⁿ = isnothing(hs) ? nothing : model.timestepper.Ψ⁻.hs

    tracers = model.tracers
    Gⁿ   = model.timestepper.Gⁿ
    ℵᵐⁱⁿ = minimum_ice_concentration(eltype(grid), model.advection)

    launch!(arch, grid, :xy, _dynamic_step_tracers!, h, ℵ, hⁿ, ℵⁿ, hs, hsⁿ, tracers, Gⁿ, Δt, ℵᵐⁱⁿ)

    return nothing
end
