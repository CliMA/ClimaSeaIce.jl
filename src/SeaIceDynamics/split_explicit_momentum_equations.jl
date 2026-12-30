using Oceananigans: instantiated_location
using Oceananigans.ImmersedBoundaries: ImmersedBoundaryGrid
using Oceananigans.Architectures: convert_to_device, architecture
using Oceananigans.BoundaryConditions: fill_halo_regions!
using Oceananigans.DistributedComputations: DistributedGrid
using Oceananigans.Grids: AbstractGrid, halo_size, topology, with_halo, peripheral_node, connected_range,
                          TwoSided, Connected, CenterFolded, FaceFolded, CenterFoldConnected, FaceFoldConnected
using Oceananigans.Utils: configure_kernel

# Sides whose halos are filled by communication or by a fold
const ConnectedSide = Union{Connected, CenterFolded, FaceFolded, CenterFoldConnected, FaceFoldConnected}
const ConnectedTopology = Union{TwoSided{<:ConnectedSide}, TwoSided{<:Any, <:ConnectedSide}}

struct SplitExplicitSolver{I, E, K}
    substeps :: I
    halo_exchange_interval :: E
    kernel_parameters :: K
end

"""
    SplitExplicitSolver(grid::AbstractGrid; substeps=120, halo_exchange_interval=substeps)

Creates a `SplitExplicitSolver` that controls the dynamical evolution of sea-ice momentum
by subcycling `substeps` times in between each ice_thermodynamics / tracer advection time step.

The default number of substeps is 120.

On a distributed grid, the velocity and stress halos are exchanged between ranks every
`halo_exchange_interval` substeps, and the halos are extended to `2 * halo_exchange_interval + 3`
so that the substeps in between need no communication. The default exchanges only once per
time step; a smaller interval allows more substeps than the local subdomain size would otherwise permit.
"""
SplitExplicitSolver(grid::AbstractGrid; substeps=120, halo_exchange_interval=substeps) =
    SplitExplicitSolver(substeps, halo_exchange_interval, :xy)

# When no grid is provided, we assume a serial grid with default kernel parameters
SplitExplicitSolver(; substeps=120, halo_exchange_interval=substeps) =
    SplitExplicitSolver(substeps, halo_exchange_interval, :xy)

const SplitExplicitMomentumEquation = SeaIceMomentumEquation{<:SplitExplicitSolver}

# Shenanigans for extending the halos in Distributed grids

function SplitExplicitSolver(grid::DistributedGrid; substeps=120, halo_exchange_interval=substeps)
    Nx, Ny, _ = size(grid)
    Hx, Hy, _ = halo_size(grid)
    TX, TY, _ = topology(grid)
    kernel_sizes = map(connected_range, (TX, TY), (Nx, Ny), (Hx, Hy))
    return SplitExplicitSolver(substeps, halo_exchange_interval, KernelParameters(kernel_sizes...))
end

maybe_extended_grid(mom::SplitExplicitMomentumEquation, grid::DistributedGrid) = maybe_extended_grid(mom.solver, grid)

# Halo-extended velocity grid for a split-explicit solver on a distributed grid.
function maybe_extended_grid(solver::SplitExplicitSolver, grid::DistributedGrid)
    old_halos = halo_size(grid)
    K = solver.halo_exchange_interval
    TX, TY, _ = topology(grid)
    Hx = TX() isa ConnectedTopology ? max(2K + 3, old_halos[1]) : old_halos[1]
    Hy = TY() isa ConnectedTopology ? max(2K + 3, old_halos[2]) : old_halos[2]

    new_halos = (Hx, Hy, old_halos[3])
    if new_halos == old_halos
        return grid
    else
        return extended_sea_ice_grid(new_halos, grid)
    end
end

# The sea-ice fields are two-dimensional, so the halo-extended copy of an immersed ocean grid is built without a
# three-dimensional active-cells map, which would otherwise be duplicated for every extended grid.
extended_sea_ice_grid(halo, grid) = with_halo(halo, grid)

function extended_sea_ice_grid(halo, grid::ImmersedBoundaryGrid)
    underlying_grid = with_halo(halo, grid.underlying_grid)
    return ImmersedBoundaryGrid(underlying_grid, grid.immersed_boundary; active_cells_map = false)
end

function materialize_solver(mom::SplitExplicitMomentumEquation, grid)
    new_auxiliaries  = Auxiliaries(mom.rheology, grid)
    new_solver       = SplitExplicitSolver(grid; substeps = mom.solver.substeps,
                                           halo_exchange_interval = mom.solver.halo_exchange_interval)
    new_basal_stress = materialize_basal_stress(mom.basal_stress, grid)
    new_free_surface = materialize_free_surface(mom.free_surface.η₀, mom.free_surface.g, grid)
    new_stress       = (bottom = materialize_stress(mom.external_momentum_stresses.bottom, grid),
                        top    = materialize_stress(mom.external_momentum_stresses.top, grid))

    # Repoint the free drift at the re-gridded stresses so it shares the same (extended) fields
    new_free_drift  = materialize_free_drift(mom.free_drift, new_stress.top, new_stress.bottom)

    return SeaIceMomentumEquation(mom.coriolis,
                                  mom.rheology,
                                  new_auxiliaries,
                                  new_solver,
                                  new_free_drift,
                                  new_stress,
                                  new_basal_stress,
                                  new_free_surface,
                                  mom.minimum_concentration,
                                  mom.minimum_mass)
end

# Same clock and fields as `update_state!`, so discrete-form boundary conditions can be evaluated
fill_halo_arguments(φ, grid, clock, fields) =
    (φ.data, φ.boundary_conditions, φ.indices, instantiated_location(φ), grid, clock, fields)

# Distributed fills take the communication buffers before the boundary-condition arguments
fill_halo_arguments(φ, grid::DistributedGrid, clock, fields) =
    (φ.data, φ.boundary_conditions, φ.indices, instantiated_location(φ), grid, φ.communication_buffers, clock, fields)

# Reset the velocities to the previous time step
# This does nothing for a FE model, but is necessary for an RK model.
reset_velocities!(u, v, timestepper) = nothing

function reset_velocities!(u, v, timestepper::SplitRungeKuttaTimeStepper)
    parent(u) .= parent(timestepper.Ψ⁻.u)
    parent(v) .= parent(timestepper.Ψ⁻.v)
    return nothing
end

# Convert once per region and keep the source arrays alive throughout the substeps.
function momentum_substep_kernels(model, dynamics, Δt)
    grid = model.velocities.u.grid
    arch = architecture(grid)

    (; rheology, free_drift, coriolis, minimum_mass, minimum_concentration, basal_stress) = dynamics
    u, v = model.velocities
    clock = model.clock
    substeps = dynamics.solver.substeps
    u_immersed_bc = u.boundary_conditions.immersed
    v_immersed_bc = v.boundary_conditions.immersed
    top_stress = dynamics.external_momentum_stresses.top
    bottom_stress = dynamics.external_momentum_stresses.bottom
    model_fields = merge(dynamics.auxiliaries.fields, model.velocities,
                         (; h = model.ice_thickness,
                            ℵ = model.ice_concentration,
                            ρ = model.sea_ice_density,
                            free_surface = dynamics.free_surface))

    params = dynamics.solver.kernel_parameters
    u_velocity_kernel!, _ = configure_kernel(arch, grid, params, _u_velocity_step!)
    v_velocity_kernel!, _ = configure_kernel(arch, grid, params, _v_velocity_step!)

    u_args = (u, grid, Δt, substeps, rheology, model_fields, free_drift, clock, coriolis,
              minimum_mass, minimum_concentration, u_immersed_bc, top_stress, bottom_stress, basal_stress, model.forcing.u)
    v_args = (v, grid, Δt, substeps, rheology, model_fields, free_drift, clock, coriolis,
              minimum_mass, minimum_concentration, v_immersed_bc, top_stress, bottom_stress, basal_stress, model.forcing.v)
    stresses_args = (model_fields, grid, rheology, Δt, u_immersed_bc, v_immersed_bc)

    return (; dynamics, u_velocity_kernel!, v_velocity_kernel!,
              u_args = convert_to_device(arch, u_args),
              v_args = convert_to_device(arch, v_args),
              stresses_args = convert_to_device(arch, stresses_args),
              preserved = (u_args, v_args, stresses_args))
end

function time_step_momentum!(model, dynamics::SplitExplicitMomentumEquation, Δt)
    grid = model.velocities.u.grid
    u, v = model.velocities
    @apply_regionally reset_velocities!(u, v, model.timestepper)
    initialize_rheology!(model, dynamics.rheology)

    update_external_stress!(dynamics.external_momentum_stresses.top, grid)
    update_external_stress!(dynamics.external_momentum_stresses.bottom, grid)
    update_free_surface!(dynamics.free_surface)

    @apply_regionally kernels = momentum_substep_kernels(model, dynamics, Δt)
    GC.@preserve kernels substep_momentum!(model, dynamics, kernels)
    finalize_rheology!(dynamics.auxiliaries.fields, dynamics.rheology)
    return nothing
end

# Distributed halo fills need the original grid to identify the communicating boundaries.
device_halo_arguments(arch, args) = convert_to_device(arch, args)
device_halo_arguments(::Distributed, args) = args

function substep_momentum!(model, dynamics, kernels)
    u, v = model.velocities
    grid = u.grid
    arch = architecture(grid)
    model_fields = fields(model)
    u_halo = fill_halo_arguments(u, grid, model.clock, model_fields)
    v_halo = fill_halo_arguments(v, grid, model.clock, model_fields)

    K = dynamics.solver.halo_exchange_interval

    GC.@preserve u_halo v_halo begin
        u_args = device_halo_arguments(arch, u_halo)
        v_args = device_halo_arguments(arch, v_halo)
        fill_halo_regions!(u_args...; only_local_halos = true)
        fill_halo_regions!(v_args...; only_local_halos = true)

        for substep in 1:dynamics.solver.substeps
            # The extended halos are valid for K substeps after each exchange.
            if substep > 1 && mod(substep - 1, K) == 0
                exchange_halos!(grid, u_args, v_args, dynamics.auxiliaries.fields, dynamics.rheology)
            end

            compute_stresses!(dynamics, kernels.stresses_args...)

            if iseven(substep)
                kernels.u_velocity_kernel!(kernels.u_args...)
                fill_halo_regions!(u_args...; only_local_halos = true)
                kernels.v_velocity_kernel!(kernels.v_args...)
                fill_halo_regions!(v_args...; only_local_halos = true)
            else
                kernels.v_velocity_kernel!(kernels.v_args...)
                fill_halo_regions!(v_args...; only_local_halos = true)
                kernels.u_velocity_kernel!(kernels.u_args...)
                fill_halo_regions!(u_args...; only_local_halos = true)
            end
        end
    end

    return nothing
end

exchange_halos!(grid, u_fill_halo_args, v_fill_halo_args, fields, rheology) = nothing

function exchange_halos!(grid::DistributedGrid, u_fill_halo_args, v_fill_halo_args, fields, rheology)
    fill_halo_regions!(u_fill_halo_args...)
    fill_halo_regions!(v_fill_halo_args...)
    fill_stress_halos!(fields, rheology)
    return nothing
end

@kernel function _u_velocity_step!(u, grid, Δt, substeps, rheology,
                                   fields, free_drift, clock, coriolis,
                                   minimum_mass, minimum_concentration,
                                   u_immersed_bc, u_top_stress, u_bottom_stress, basal_stress, u_forcing)

    i, j = @index(Global, NTuple)
    kᴺ   = size(grid, 3)

    mᵢ = ℑxᶠᵃᵃ(i, j, kᴺ, grid, ice_mass, fields.h, fields.ℵ, fields.ρ)
    ℵᵢ = ℑxᶠᵃᵃ(i, j, kᴺ, grid, fields.ℵ)

    Δτ = compute_substep_Δtᶠᶜᶜ(i, j, grid, Δt, rheology, substeps, fields)

    Gu = u_velocity_tendency(i, j, grid, Δτ, rheology, fields, clock, coriolis,
                             u_immersed_bc, u_top_stress, u_bottom_stress, u_forcing)

    # The external stresses act over the ice-covered fraction; the basal stress carries its own
    τuᵢ = ( implicit_τx_coefficient(i, j, kᴺ, grid, u_bottom_stress, clock, fields) / mᵢ * ℵᵢ
          - implicit_τx_coefficient(i, j, kᴺ, grid, u_top_stress, clock, fields) / mᵢ * ℵᵢ
          + basal_τx_coefficient(i, j, kᴺ, grid, basal_stress, fields) / mᵢ)

    τuᵢ = ifelse(mᵢ ≤ 0, zero(grid), τuᵢ)
    uᴰ  = @inbounds (u[i, j, 1] + Δτ * Gu) / (1 + Δτ * τuᵢ) # dynamical velocity
    uᶠ  = free_drift_u(i, j, kᴺ, grid, free_drift, clock, fields) # free drift velocity

    # If the ice mass or the ice concentration are below a certain threshold,
    # the sea ice velocity is set to the free drift velocity. If no ice is
    # present above roundoff, the sea ice velocity is set to zero.
    marginal_ice = (mᵢ > eps(typeof(mᵢ))) & (ℵᵢ > eps(typeof(ℵᵢ)))
    active_ice = (mᵢ ≥ minimum_mass) & (ℵᵢ ≥ minimum_concentration)
    active  = !peripheral_node(i, j, kᴺ, grid, Face(), Center(), Center())

    @inbounds u[i, j, 1] = ifelse(active_ice, uᴰ, ifelse(marginal_ice, uᶠ, zero(grid))) * active
end

@kernel function _v_velocity_step!(v, grid, Δt, substeps, rheology,
                                   fields, free_drift, clock, coriolis,
                                   minimum_mass, minimum_concentration,
                                   v_immersed_bc, v_top_stress, v_bottom_stress, basal_stress, v_forcing)

    i, j = @index(Global, NTuple)
    kᴺ   = size(grid, 3)

    mᵢ = ℑyᵃᶠᵃ(i, j, kᴺ, grid, ice_mass, fields.h, fields.ℵ, fields.ρ)
    ℵᵢ = ℑyᵃᶠᵃ(i, j, kᴺ, grid, fields.ℵ)

    Δτ = compute_substep_Δtᶜᶠᶜ(i, j, grid, Δt, rheology, substeps, fields)

    Gv = v_velocity_tendency(i, j, grid, Δτ, rheology, fields, clock, coriolis,
                             v_immersed_bc, v_top_stress, v_bottom_stress, v_forcing)

    # Implicit part of the stress that depends linearly on the velocity
    τvᵢ = ( implicit_τy_coefficient(i, j, kᴺ, grid, v_bottom_stress, clock, fields) / mᵢ * ℵᵢ
          - implicit_τy_coefficient(i, j, kᴺ, grid, v_top_stress, clock, fields) / mᵢ * ℵᵢ
          + basal_τy_coefficient(i, j, kᴺ, grid, basal_stress, fields) / mᵢ)

    τvᵢ = ifelse(mᵢ ≤ 0, zero(grid), τvᵢ)

    vᴰ = @inbounds (v[i, j, 1] + Δτ * Gv) / (1 + Δτ * τvᵢ)# dynamical velocity
    vᶠ = free_drift_v(i, j, kᴺ, grid, free_drift, clock, fields)  # free drift velocity

    # If the ice mass or the ice concentration are below a certain threshold,
    # the sea ice velocity is set to the free drift velocity. If no ice is
    # present above roundoff, the sea ice velocity is set to zero.
    marginal_ice = (mᵢ > eps(typeof(mᵢ))) & (ℵᵢ > eps(typeof(ℵᵢ)))
    active_ice = (mᵢ ≥ minimum_mass) & (ℵᵢ ≥ minimum_concentration)
    active  = !peripheral_node(i, j, kᴺ, grid, Center(), Face(), Center())

    @inbounds v[i, j, 1] = ifelse(active_ice, vᴰ, ifelse(marginal_ice, vᶠ, zero(grid))) * active
end
