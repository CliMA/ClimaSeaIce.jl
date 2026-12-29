using Oceananigans.Fields: flattened_unique_values, ZeroField
using Oceananigans.BoundaryConditions: cache_boundary_conditions!, step_boundary_conditions!
using Oceananigans.ImmersedBoundaries: mask_immersed_field_xy!
using Oceananigans.OutputReaders: extract_field_time_series, update_field_time_series!
using Oceananigans.TimeSteppers: maybe_prepare_first_time_step!
using Oceananigans.Units: Time
using Oceananigans.Utils: kernel_time_step

using .SeaIceDynamics: time_step_momentum!
using .SeaIceThermodynamics: thermodynamic_time_step!

const FESeaIceModel = SeaIceModel{<:Any, <:Any, <:Any, <:Any, <:ForwardEulerTimeStepper}

# We separate the thermodynamic step from the advection (dynamic) step.
# The thermodynamic step is column physics and is performed all at once.
function Oceananigans.TimeSteppers.time_step!(model::FESeaIceModel, Δt; kwargs...)

    # Be paranoid and update state at iteration 0
    maybe_prepare_first_time_step!(model, Δt, [])

    cache_boundary_conditions!(model)

    Δt_kernel = kernel_time_step(architecture(model.grid), model.grid, Δt)

    # Compute advective tendencies and update advected tracers
    compute_tendencies!(model, Δt_kernel)

    # This is an implicit (or split-explicit) step to advance momentum.
    time_step_momentum!(model, model.dynamics, Δt_kernel)

    # Dynamic step for tracers
    dynamic_time_step!(model, Δt_kernel)
    step_boundary_conditions!(prognostic_fields(model), model.clock, fields(model), Δt_kernel)

    # Perform the thermodynamic step
    thermodynamic_time_step!(model, model.ice_thermodynamics, model.snow_thermodynamics, Δt_kernel)

    tick!(model.clock, Δt)
    update_state!(model)

    return nothing
end

function dynamic_time_step!(model::FESeaIceModel, Δt)
    grid = model.grid
    arch = architecture(grid)

    h  = model.ice_thickness
    ℵ  = model.ice_concentration
    hs = model.snow_thickness
    tracers = model.tracers

    Gⁿ = model.timestepper.Gⁿ
    ℵᵐⁱⁿ = minimum_ice_concentration(eltype(grid), model.advection)

    # Remap column properties while h and ℵ still contain the donor-cell state.
    remap_column_tracers!(model, model.advection, Δt)

    launch!(arch, grid, :xy, _dynamic_step_tracers!, h, ℵ, h, ℵ, hs, hs, tracers, Gⁿ, Δt, ℵᵐⁱⁿ)

    # Horizontal transport changes thickness before the column solve.
    sync_column_grid_interfaces!(model.ice_thermodynamics, grid, h)

    return nothing
end

# `Gⁿ.h` and `Gⁿ.hs` carry the tendencies of the contents `𝓋 = ℵ·h` and `𝓋s = ℵ·hs`, from which the
# thicknesses are recovered as `h = 𝓋/ℵ`.
@kernel function _dynamic_step_tracers!(h, ℵ, hⁿ, ℵⁿ, hs, hsⁿ, tracers, Gⁿ, Δt, ℵᵐⁱⁿ)
    i, j = @index(Global, NTuple)
    k = 1

    G𝓋ⁿ = Gⁿ.h
    Gℵⁿ = Gⁿ.ℵ

    # Under Forward Euler the `ⁿ` arguments alias the output fields, so read before writing.
    𝓋sⁿ = snow_content(i, j, k, hsⁿ, ℵⁿ)

    @inbounds begin
        𝓋ⁿ = hⁿ[i, j, k] * ℵⁿ[i, j, k]
        𝓋⁺ = max(zero(𝓋ⁿ), 𝓋ⁿ + Δt * G𝓋ⁿ[i, j, k])
        ℵ⁺ = max(zero(𝓋ⁿ), ℵⁿ[i, j, k] + Δt * Gℵⁿ[i, j, k])

        empty = (𝓋⁺ ≤ zero(𝓋ⁿ)) | (ℵ⁺ < ℵᵐⁱⁿ)
        h⁺ = ifelse(ℵ⁺ > 0, 𝓋⁺ / ℵ⁺, zero(𝓋⁺))

        # Ridging: cap concentration at 1 and fold the excess into thickness, conserving 𝓋⁺.
        h⁺ = ifelse(ℵ⁺ > 1, 𝓋⁺, h⁺)
        ℵ⁺ = min(ℵ⁺, one(ℵ⁺))

        h⁺ = ifelse(empty, zero(h⁺), h⁺)
        ℵ⁺ = ifelse(empty, zero(ℵ⁺), ℵ⁺)

        h[i, j, k] = h⁺
        ℵ[i, j, k] = ℵ⁺
    end

    dynamic_step_snow!(i, j, k, hs, 𝓋sⁿ, ℵ⁺, Gⁿ, Δt)
end

@inline minimum_ice_concentration(FT) = convert(FT, 1e-11)
@inline minimum_ice_concentration(FT, advection) = minimum_ice_concentration(FT)

@inline snow_content(i, j, k, ::Nothing, ℵⁿ) = nothing
@inline snow_content(i, j, k, hsⁿ, ℵⁿ) = @inbounds hsⁿ[i, j, k] * ℵⁿ[i, j, k]

@inline dynamic_step_snow!(i, j, k, ::Nothing, args...) = nothing

@inline function dynamic_step_snow!(i, j, k, hs, 𝓋sⁿ, ℵ⁺, Gⁿ, Δt)
    @inbounds begin
        𝓋s⁺ = max(zero(𝓋sⁿ), 𝓋sⁿ + Δt * Gⁿ.hs[i, j, k])
        hs[i, j, k] = ifelse(ℵ⁺ > 0, 𝓋s⁺ / ℵ⁺, zero(𝓋s⁺))
    end
    return nothing
end
