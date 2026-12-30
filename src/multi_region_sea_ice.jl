#####
##### Sea ice on multi-region grids.
#####
##### The column physics, tracer tendencies, and momentum solver kernels run region by region through
##### `@apply_regionally`. Across `ConformalCubedSphereGrid` panel seams, horizontal vectors
##### (velocities, external stresses, external velocities) and symmetric stress tensors are rotated
##### into the receiving panel's basis.
#####

using Oceananigans.MultiRegion: MultiRegionGrids, ConformalCubedSphereGridOfSomeKind, CubedSphereField
using Oceananigans.Utils: Utils, @regional, getregion, _getregion, Iterate

using .Rheologies: Auxiliaries, ElastoViscoPlasticRheology, compute_stresses!
using .SeaIceDynamics: SeaIceDynamics, SeaIceMomentumEquation, SemiImplicitStress, StressBalanceFreeDrift,
                       ExplicitMomentumEquation, AbstractFreeDriftDynamics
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

function SeaIceDynamics.substep_momentum!(model::MultiRegionSeaIceModel, dynamics, kernels::MultiRegionObject)
    u, v = model.velocities
    grid = u.grid
    clock = model.clock
    panels = kernels.regional_objects
    model_fields = fields(model)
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

# External velocities on the ice grid still need to be rotated across panel seams.
SeaIceDynamics.fill_shared_velocity_halos!(u::CubedSphereXComponent, v::CubedSphereYComponent) =
    fill_horizontal_vector_halo_regions!(u, v)

# Older Oceananigans accepts arbitrary keywords but ignores `signed` on a single face-face field.
const supports_signed_shear = :signed in Base.kwarg_decl(which(fill_halo_regions!, Tuple{CubedSphereShearStress}))

function fill_stress_halo_regions!(σ₁₁::CubedSphereNormalStress, σ₂₂::CubedSphereNormalStress,
                                   σ₁₂::CubedSphereShearStress, args...; kwargs...)
    fill_halo_regions!(σ₁₁, σ₂₂, args...; signed = false, kwargs...)
    fill_halo_regions!(σ₁₂, args...; signed = true, kwargs...)
    if !supports_signed_shear
        panels = Iterate(Utils.regions(σ₁₂.grid))
        @apply_regionally rotate_shear_halos!(σ₁₂, panels)
    end
    return nothing
end

# Only quarter-turn seams reverse the shear. Even panels transpose the odd-panel pattern.
function rotate_shear_halos!(σ₁₂, panel)
    N = size(σ₁₂.grid, 1)
    H = halo_size(σ₁₂.grid)[1]
    launch!(architecture(σ₁₂.grid), σ₁₂.grid, (N+1, H), _rotate_shear_halos!, σ₁₂, N, isodd(panel))
    return nothing
end

@kernel function _rotate_shear_halos!(σ₁₂, N, odd)
    i, h = @index(Global, NTuple)
    # West edge, north edge and the southern extension of the east edge on odd panels.
    x = ifelse(odd, 1-h, i)
    y = ifelse(odd, i, 1-h)
    a = min(i+1, N+1)
    b = ifelse(i == N+1, 1-h, N+h)
    # The north fill overwrites the northeast vertex of even panels without a rotation.
    sign = ifelse(!odd & (i == N) & (h == 1), 1, -1)
    @inbounds σ₁₂[x, y, 1] *= -1
    @inbounds σ₁₂[ifelse(odd, a, b), ifelse(odd, b, a), 1] *= sign
end

fill_substep_stress_halo_regions!(fields, rheology, grid) = nothing

function fill_substep_stress_halo_regions!(fields, ::ElastoViscoPlasticRheology, ::ConformalCubedSphereGridOfSomeKind)
    fill_stress_halo_regions!(fields.σ₁₁, fields.σ₂₂, fields.σ₁₂)
    fill_halo_regions!(fields.α)
    return nothing
end
