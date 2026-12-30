#####
##### Sea ice on multi-region grids.
#####
##### The column physics, tracer tendencies, and momentum solver kernels run region by region through
##### `@apply_regionally`. Across `ConformalCubedSphereGrid` panel seams, horizontal vectors
##### (velocities, external stresses, external velocities) and symmetric stress tensors are rotated
##### into the receiving panel's basis.
#####

using Oceananigans.Architectures: convert_to_device
using Oceananigans.MultiRegion: MultiRegionGrids, ConformalCubedSphereGridOfSomeKind, CubedSphereField
using Oceananigans.Utils: Utils, @regional, getregion, _getregion, configure_kernel

using .Rheologies: Auxiliaries, ElastoViscoPlasticRheology, compute_stresses!, initialize_rheology!, finalize_rheology!
using .SeaIceDynamics: SeaIceDynamics, SeaIceMomentumEquation, SemiImplicitStress, StressBalanceFreeDrift,
                       SplitExplicitMomentumEquation, ExplicitMomentumEquation, AbstractFreeDriftDynamics,
                       _u_velocity_step!, _v_velocity_step!, reset_velocities!, update_external_stress!,
                       update_free_surface!
using .SeaIceThermodynamics: SlabThermodynamics, ConductiveFlux, IceSnowConductiveFlux
using .SeaIceThermodynamics.HeatBoundaryConditions: FluxFunction, PrescribedTemperature, IceWaterThermalEquilibrium

const MultiRegionSeaIceModel = SeaIceModel{<:MultiRegionGrids}

@inline Utils.isregional(::MultiRegionSeaIceModel) = true
@inline Utils.regions(model::MultiRegionSeaIceModel) = Utils.regions(model.grid)

# Containers that may hold multi-region fields
@regional SeaIceModel, SeaIceMomentumEquation, Auxiliaries, SemiImplicitStress, StressBalanceFreeDrift,
          SlabThermodynamics, ConductiveFlux, IceSnowConductiveFlux, PrescribedTemperature, IceWaterThermalEquilibrium

@inline Utils.getregion(ts::ForwardEulerTimeStepper{FT}, r) where FT =
    regional_forward_euler_timestepper(FT, _getregion(ts.Gⁿ, r), _getregion(ts.implicit_solver, r))

@inline Utils._getregion(ts::ForwardEulerTimeStepper{FT}, r) where FT =
    regional_forward_euler_timestepper(FT, getregion(ts.Gⁿ, r), getregion(ts.implicit_solver, r))

@inline regional_forward_euler_timestepper(FT, Gⁿ::GT, implicit_solver::IT) where {GT, IT} =
    ForwardEulerTimeStepper{FT, GT, IT}(Gⁿ, implicit_solver)

@inline Utils.getregion(flux::FluxFunction{P, T}, r) where {P, T} =
    FluxFunction{T}(_getregion(flux.func, r), _getregion(flux.parameters, r))

@inline Utils._getregion(flux::FluxFunction{P, T}, r) where {P, T} =
    FluxFunction{T}(getregion(flux.func, r), getregion(flux.parameters, r))

#####
##### Split-explicit momentum solver: the kernels of every substep run region by region,
##### and the velocity halos are filled across the regions after every update.
#####

# The device-converted kernels and arguments of the substeps of one region
function regional_momentum_substeps(model, dynamics, Δt)
    grid = model.velocities.u.grid
    arch = architecture(grid)

    rheology      = dynamics.rheology
    u, v          = model.velocities
    free_drift    = dynamics.free_drift
    clock         = model.clock
    coriolis      = dynamics.coriolis
    massmin       = dynamics.minimum_mass
    ℵmin          = dynamics.minimum_concentration
    u_forcing     = model.forcing.u
    v_forcing     = model.forcing.v
    u_immersed_bc = u.boundary_conditions.immersed
    v_immersed_bc = v.boundary_conditions.immersed
    top_stress    = dynamics.external_momentum_stresses.top
    basal_stress  = dynamics.basal_stress
    bottom_stress = dynamics.external_momentum_stresses.bottom
    substeps      = dynamics.solver.substeps
    model_fields  = merge(dynamics.auxiliaries.fields, model.velocities,
                          (; h = model.ice_thickness,
                             ℵ = model.ice_concentration,
                             ρ = model.sea_ice_density,
                             free_surface = dynamics.free_surface))

    params = dynamics.solver.kernel_parameters
    u_velocity_kernel!, _ = configure_kernel(arch, grid, params, _u_velocity_step!)
    v_velocity_kernel!, _ = configure_kernel(arch, grid, params, _v_velocity_step!)

    u_args = (u, grid, Δt, substeps, rheology, model_fields, free_drift, clock, coriolis, massmin, ℵmin, u_immersed_bc, top_stress, bottom_stress, basal_stress, u_forcing)
    v_args = (v, grid, Δt, substeps, rheology, model_fields, free_drift, clock, coriolis, massmin, ℵmin, v_immersed_bc, top_stress, bottom_stress, basal_stress, v_forcing)
    stresses_args = (model_fields, grid, rheology, Δt, u_immersed_bc, v_immersed_bc)

    return (; dynamics, u_velocity_kernel!, v_velocity_kernel!,
              u_args = convert_to_device(arch, u_args),
              v_args = convert_to_device(arch, v_args),
              stresses_args = convert_to_device(arch, stresses_args),
              preserved = (u_args, v_args, stresses_args))
end

function SeaIceDynamics.time_step_momentum!(model::MultiRegionSeaIceModel, dynamics::SplitExplicitMomentumEquation, Δt)
    grid  = model.velocities.u.grid
    u, v  = model.velocities
    clock = model.clock

    @apply_regionally reset_velocities!(u, v, model.timestepper)
    initialize_rheology!(model, dynamics.rheology)

    update_external_stress!(dynamics.external_momentum_stresses.top, grid)
    update_external_stress!(dynamics.external_momentum_stresses.bottom, grid)
    update_free_surface!(dynamics.free_surface)

    panels = map(r -> regional_momentum_substeps(getregion(model, r), getregion(dynamics, r), Δt), Tuple(Utils.regions(grid)))
    model_fields = fields(model)

    GC.@preserve panels begin
        fill_horizontal_vector_halo_regions!(u, v, clock, model_fields)

        for substep in 1:dynamics.solver.substeps
            for p in panels
                compute_stresses!(p.dynamics, p.stresses_args...)
            end
            fill_substep_stress_halo_regions!(dynamics.auxiliaries.fields, dynamics.rheology, grid)

            # Alternating leap-frog, as on a single region
            if iseven(substep)
                foreach(p -> p.u_velocity_kernel!(p.u_args...), panels)
                fill_horizontal_vector_halo_regions!(u, v, clock, model_fields)
                foreach(p -> p.v_velocity_kernel!(p.v_args...), panels)
                fill_horizontal_vector_halo_regions!(u, v, clock, model_fields)
            else
                foreach(p -> p.v_velocity_kernel!(p.v_args...), panels)
                fill_horizontal_vector_halo_regions!(u, v, clock, model_fields)
                foreach(p -> p.u_velocity_kernel!(p.u_args...), panels)
                fill_horizontal_vector_halo_regions!(u, v, clock, model_fields)
            end
        end
    end

    finalize_rheology!(dynamics.auxiliaries.fields, dynamics.rheology)

    return nothing
end

SeaIceDynamics.time_step_momentum!(::MultiRegionSeaIceModel, ::ExplicitMomentumEquation, Δt) =
    throw(ArgumentError("The ExplicitSolver is not implemented on multi-region grids: use a SplitExplicitSolver."))

SeaIceDynamics.time_step_momentum!(::MultiRegionSeaIceModel, ::AbstractFreeDriftDynamics, args...) =
    throw(ArgumentError("Free drift as the only dynamics is not implemented on multi-region grids."))

SeaIceDynamics.compute_momentum_tendencies!(::MultiRegionSeaIceModel, ::ExplicitMomentumEquation, Δt) =
    throw(ArgumentError("The ExplicitSolver is not implemented on multi-region grids: use a SplitExplicitSolver."))

#####
##### Conformal cubed-sphere grid: horizontal vectors and symmetric stress tensors
#####
##### Across ±90° rotated panel seams (R = [0 ±1; ∓1 0]), a symmetric tensor σ transforms as
##### R [σ₁₁ σ₁₂; σ₁₂ σ₂₂] Rᵀ = [σ₂₂ -σ₁₂; -σ₁₂ σ₁₁]: the normal stresses swap with +1 sign
##### (`signed = false`) and the off-diagonal shear stress σ₁₂ flips sign (`signed = true`).
#####

const CubedSphereXComponent   = CubedSphereField{<:Face, <:Center}
const CubedSphereYComponent   = CubedSphereField{<:Center, <:Face}
const CubedSphereNormalStress = CubedSphereField{<:Center, <:Center}
const CubedSphereShearStress  = CubedSphereField{<:Face, <:Face}

fill_horizontal_vector_halo_regions!(u::CubedSphereXComponent, v::CubedSphereYComponent, args...; kwargs...) =
    fill_halo_regions!(u, v, args...; signed = true, kwargs...)

function fill_symmetric_tensor_halo_regions!(σ₁₁::CubedSphereNormalStress, σ₂₂::CubedSphereNormalStress,
                                             σ₁₂::CubedSphereShearStress, args...; kwargs...)
    fill_halo_regions!(σ₁₁, σ₂₂, args...; signed = false, kwargs...)
    fill_halo_regions!(σ₁₂, args...; signed = true, kwargs...)
    return nothing
end

fill_substep_stress_halo_regions!(fields, rheology, grid) = nothing

function fill_substep_stress_halo_regions!(fields, ::ElastoViscoPlasticRheology, ::ConformalCubedSphereGridOfSomeKind)
    fill_symmetric_tensor_halo_regions!(fields.σ₁₁, fields.σ₂₂, fields.σ₁₂)
    fill_halo_regions!(fields.α)
    return nothing
end
