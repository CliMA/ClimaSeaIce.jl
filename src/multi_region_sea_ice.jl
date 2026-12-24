#####
##### Sea ice on multi-region grids.
#####
##### The column physics, the tracer tendencies and the kernels of the momentum solver run region by region
##### through `@apply_regionally`. What couples the regions is the halo filling: on a `YinYangGrid` every halo
##### is interpolated from the other panel, whose basis differs, so horizontal vectors (velocities, external
##### stresses, external velocities) and the symmetric stress tensor of the rheology are rotated into the
##### receiving panel's basis.
#####

using Oceananigans.Architectures: convert_to_device, on_architecture, CPU
using Oceananigans.Fields: interior
using Oceananigans.Grids: halo_size
using Oceananigans.MultiRegion: owned_weights, MultiRegionGrids, YinYangGridOfSomeKind, YinYangField, YinYangXComponent, YinYangYComponent,
                                YinYangInterpolationTable, yin_yang_connectivity, yin_yang_interpolation,
                                yin_yang_panel_face_coordinates, yin_yang_rotation_angle, panel_frame, halo_nodes,
                                donor_fractional_indices, interpolate_donor, launch_yin_yang_interpolation!
using Oceananigans.Utils: Utils, @regional, getregion, _getregion, configure_kernel

using .Rheologies: Rheologies, Auxiliaries, compute_stresses!, initialize_rheology!, finalize_rheology!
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

# The data of a multi-region field, e.g. the surface temperature that `PrescribedTemperature(field.data)` holds,
# wraps back into a field that shares it (an upstream candidate for Oceananigans.Fields)
Oceananigans.Fields.field(loc, data::MultiRegionObject, grid::MultiRegionGrids) = Field(map(instantiate, loc), grid; data)

#####
##### Split-explicit momentum solver: the kernels of every substep run region by region,
##### and the velocity halos are filled across the regions after every update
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
##### Yin-Yang grid: horizontal vectors
#####

fill_horizontal_vector_halo_regions!(u::YinYangXComponent, v::YinYangYComponent, args...; kwargs...) =
    fill_halo_regions!((u, v), args...; kwargs...)

#####
##### Yin-Yang grid: symmetric tensors with the normal components at (Center, Center) and the shear at (Face, Face).
##### All three components of the other panel are interpolated to each halo node and the tensor is rotated into this
##### panel's basis, σ′ = R σ Rᵀ, with the rotation R that the velocity halos use.
#####

struct YinYangTensorTables{T}
    center_center :: T                # (Center, Center) receivers from (Center, Center) donors
    center_center_from_face_face :: T # (Center, Center) receivers from (Face, Face) donors
    face_face :: T                    # (Face, Face) receivers from (Face, Face) donors
    face_face_from_center_center :: T # (Face, Face) receivers from (Center, Center) donors
end

# The tables depend only on the grid: they are built once per grid, on the CPU, and kept here.
const yin_yang_tensor_tables = IdDict{Any, Any}()

function YinYangTensorTables(grid::YinYangGridOfSomeKind)
    interpolation = yin_yang_interpolation(grid)
    return get!(yin_yang_tensor_tables, interpolation) do
        connectivity = yin_yang_connectivity(grid)
        arch = architecture(grid)
        FT = eltype(grid)
        λᶠ, φᶠ = yin_yang_panel_face_coordinates(connectivity.core_size, connectivity.overlap)
        frame = panel_frame(λᶠ, φᶠ)
        interior_size = (length(λᶠ) - 1, length(φᶠ) - 1)
        receivers = halo_nodes(interior_size, halo_size(grid)[1:2])

        function cross_table(receiver_location, donor_location)
            donors = [donor_fractional_indices(i, j, frame, receiver_location, donor_location) for (i, j) in receivers]
            fractional_indices = [(i★, j★) for (i★, j★, _, _) in donors]
            ψ = [yin_yang_rotation_angle(λ″, φ″) for (_, _, λ″, φ″) in donors]
            return YinYangInterpolationTable(arch, FT, connectivity.stencil_width, receivers, fractional_indices, ψ, interior_size)
        end

        C, F = Center(), Face()
        YinYangTensorTables(interpolation.center_center, cross_table((C, C), (F, F)),
                            interpolation.face_face,     cross_table((F, F), (C, C)))
    end
end

const YinYangNormalStress = YinYangField{<:Center, <:Center}
const YinYangShearStress  = YinYangField{<:Face, <:Face}

function fill_symmetric_tensor_halo_regions!(σ₁₁::YinYangNormalStress, σ₂₂::YinYangNormalStress, σ₁₂::YinYangShearStress,
                                             args...; kwargs...)
    grid = σ₁₁.grid
    tables = YinYangTensorTables(grid)
    ℓᶜᶜ = Oceananigans.instantiated_location(σ₁₁)
    ℓᶠᶠ = Oceananigans.instantiated_location(σ₁₂)

    for r in 1:2
        donor = 3 - r
        panel = getregion(grid, r)
        donor_grid = getregion(grid, donor)
        σ₁₁ʳ, σ₂₂ʳ, σ₁₂ʳ = getregion(σ₁₁.data, r), getregion(σ₂₂.data, r), getregion(σ₁₂.data, r)
        σ₁₁ᵈ, σ₂₂ᵈ, σ₁₂ᵈ = getregion(σ₁₁.data, donor), getregion(σ₂₂.data, donor), getregion(σ₁₂.data, donor)

        launch_yin_yang_interpolation!(panel, axes(σ₁₁ʳ, 3), tables.center_center, _interpolate_yin_yang_normal_stresses!,
                                       σ₁₁ʳ, σ₂₂ʳ, σ₁₁ᵈ, σ₂₂ᵈ, σ₁₂ᵈ, donor_grid, ℓᶜᶜ, ℓᶠᶠ,
                                       tables.center_center, tables.center_center_from_face_face)

        launch_yin_yang_interpolation!(panel, axes(σ₁₂ʳ, 3), tables.face_face, _interpolate_yin_yang_shear_stress!,
                                       σ₁₂ʳ, σ₁₁ᵈ, σ₂₂ᵈ, σ₁₂ᵈ, donor_grid, ℓᶜᶜ, ℓᶠᶠ,
                                       tables.face_face_from_center_center, tables.face_face)
    end

    return nothing
end

# With R = [cosψ -sinψ; sinψ cosψ], the rotation of the velocity halos
@inline rotated_σ₁₁(σ₁₁, σ₂₂, σ₁₂, cosψ, sinψ) = cosψ^2 * σ₁₁ - 2 * cosψ * sinψ * σ₁₂ + sinψ^2 * σ₂₂
@inline rotated_σ₂₂(σ₁₁, σ₂₂, σ₁₂, cosψ, sinψ) = sinψ^2 * σ₁₁ + 2 * cosψ * sinψ * σ₁₂ + cosψ^2 * σ₂₂
@inline rotated_σ₁₂(σ₁₁, σ₂₂, σ₁₂, cosψ, sinψ) = cosψ * sinψ * (σ₁₁ - σ₂₂) + (cosψ^2 - sinψ^2) * σ₁₂

@kernel function _interpolate_yin_yang_normal_stresses!(σ₁₁, σ₂₂, σ₁₁ᵈ, σ₂₂ᵈ, σ₁₂ᵈ, donor_grid, ℓᶜᶜ, ℓᶠᶠ, normal_table, shear_table)
    n, k = @index(Global, NTuple)
    @inbounds begin
        i = normal_table.receivers.i[n]
        j = normal_table.receivers.j[n]
        σ̃₁₁ = interpolate_donor(σ₁₁ᵈ, donor_grid, ℓᶜᶜ, normal_table, n, k)
        σ̃₂₂ = interpolate_donor(σ₂₂ᵈ, donor_grid, ℓᶜᶜ, normal_table, n, k)
        σ̃₁₂ = interpolate_donor(σ₁₂ᵈ, donor_grid, ℓᶠᶠ, shear_table, n, k)
        cosψ = normal_table.rotation.cosψ[n]
        sinψ = normal_table.rotation.sinψ[n]
        σ₁₁[i, j, k] = rotated_σ₁₁(σ̃₁₁, σ̃₂₂, σ̃₁₂, cosψ, sinψ)
        σ₂₂[i, j, k] = rotated_σ₂₂(σ̃₁₁, σ̃₂₂, σ̃₁₂, cosψ, sinψ)
    end
end

@kernel function _interpolate_yin_yang_shear_stress!(σ₁₂, σ₁₁ᵈ, σ₂₂ᵈ, σ₁₂ᵈ, donor_grid, ℓᶜᶜ, ℓᶠᶠ, normal_table, shear_table)
    n, k = @index(Global, NTuple)
    @inbounds begin
        i = shear_table.receivers.i[n]
        j = shear_table.receivers.j[n]
        σ̃₁₁ = interpolate_donor(σ₁₁ᵈ, donor_grid, ℓᶜᶜ, normal_table, n, k)
        σ̃₂₂ = interpolate_donor(σ₂₂ᵈ, donor_grid, ℓᶜᶜ, normal_table, n, k)
        σ̃₁₂ = interpolate_donor(σ₁₂ᵈ, donor_grid, ℓᶠᶠ, shear_table, n, k)
        cosψ = shear_table.rotation.cosψ[n]
        sinψ = shear_table.rotation.sinψ[n]
        σ₁₂[i, j, k] = rotated_σ₁₂(σ̃₁₁, σ̃₂₂, σ̃₁₂, cosψ, sinψ)
    end
end

#####
##### Yin-Yang grid: seam budget of the transported contents.
#####
##### Each panel steps all of its cells with its own fluxes, so the two panels disagree on the flux through the
##### curve that divides the sphere between them, and the owned content Σ w Az c of a transported quantity c changes
##### by the seam budget E = Σ w Az G of its tendency G, which is a pure flux divergence. As Oceananigans'
##### `YinYangConservationFixer` does for the ocean tracers, the budget is removed from the tendency in proportion
##### to the content: G -= (E / Σ w Az |c|) |c|. The correction is global and multiplicative (it cannot change the
##### sign of c nor create ice where there is none), and makes the owned ice volume, ice area and snow volume
##### change only by what the positivity floor and the ridging cap of the tracer step change.
#####

const yin_yang_seam_budget_correction = Ref(true) # switched off only to measure the uncorrected seam budget
const yin_yang_owned_areas = IdDict{Any, Any}()

# Owned weight times horizontal area of every interior cell, in Float64 for the reductions, built once per grid
function owned_areas(grid::YinYangGridOfSomeKind)
    return get!(yin_yang_owned_areas, yin_yang_interpolation(grid)) do
        arch = architecture(grid)
        cpu_grid = on_architecture(CPU(), grid)
        weights = owned_weights(cpu_grid)
        Nx, Ny, Nz = size(cpu_grid)
        areas = map(1:2) do r
            panel = getregion(cpu_grid, r)
            w = getregion(weights, r)
            on_architecture(arch, [Float64(w[i, j, 1]) * Float64(Azᶜᶜᶜ(i, j, Nz, panel)) for i in 1:Nx, j in 1:Ny])
        end
        MultiRegionObject(Tuple(areas))
    end
end

@inline horizontal_interior(field, r) = interior(getregion(field, r), :, :, 1)

# The rate E / Σ w Az |c| for the tendency G of the content c = a b (or c = a for b = nothing)
function seam_budget_removal_rate(areas, G, a, b)
    E = 0.0
    A = 0.0
    for r in 1:2
        wA = getregion(areas, r)
        E += sum(wA .* Float64.(horizontal_interior(G, r)))
        A += sum(wA .* content_magnitude(horizontal_interior(a, r), isnothing(b) ? nothing : horizontal_interior(b, r)))
    end
    return ifelse(A > 0, E / A, zero(E))
end

@inline content_magnitude(a, ::Nothing) = abs.(Float64.(a))
@inline content_magnitude(a, b) = abs.(Float64.(a) .* Float64.(b))

correct_tracer_seam_budget!(model, grid) = nothing

function correct_tracer_seam_budget!(model, grid::YinYangGridOfSomeKind)
    (yin_yang_seam_budget_correction[] && !isnothing(model.advection)) || return nothing

    areas = owned_areas(grid)
    Gⁿ = model.timestepper.Gⁿ
    h, ℵ, hs = model.ice_thickness, model.ice_concentration, model.snow_thickness
    FT = eltype(grid)

    r𝓋 = convert(FT, seam_budget_removal_rate(areas, Gⁿ.h, h, ℵ))
    rℵ = convert(FT, seam_budget_removal_rate(areas, Gⁿ.ℵ, ℵ, nothing))
    rs = isnothing(hs) ? zero(FT) : convert(FT, seam_budget_removal_rate(areas, Gⁿ.hs, hs, ℵ))

    @apply_regionally remove_seam_budget!(Gⁿ, grid, h, ℵ, hs, r𝓋, rℵ, rs)

    return nothing
end

remove_seam_budget!(Gⁿ, grid, h, ℵ, hs, r𝓋, rℵ, rs) =
    launch!(architecture(grid), grid, :xy, _remove_seam_budget!, Gⁿ, h, ℵ, hs, r𝓋, rℵ, rs)

@kernel function _remove_seam_budget!(Gⁿ, h, ℵ, hs, r𝓋, rℵ, rs)
    i, j = @index(Global, NTuple)
    @inbounds begin
        ℵᵢ = ℵ[i, j, 1]
        Gⁿ.h[i, j, 1] -= r𝓋 * abs(h[i, j, 1] * ℵᵢ)
        Gⁿ.ℵ[i, j, 1] -= rℵ * abs(ℵᵢ)
    end
    remove_snow_seam_budget!(i, j, Gⁿ, hs, ℵ, rs)
end

@inline remove_snow_seam_budget!(i, j, Gⁿ, ::Nothing, ℵ, rs) = nothing
@inline remove_snow_seam_budget!(i, j, Gⁿ, hs, ℵ, rs) = @inbounds Gⁿ.hs[i, j, 1] -= rs * abs(hs[i, j, 1] * ℵ[i, j, 1])
