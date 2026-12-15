#####
##### Boundary contributions to the column energy solve at the boundary face kᶠ (1 at the base, Nz + 1 at the top) of
##### cell k. External heat fluxes are upward-positive: a direct flux enters the top cell as -Qᵘ and the bottom cell as +Qᵇ.
##### Dirichlet boundaries add an implicit conductance and a conductive flux.
#####

@inline column_boundary_energy_factor(bc, i, j, k, kᶠ, grid, auxiliary, fields, Δt) = zero(Δt)

@inline function column_boundary_energy_factor(bc::ColumnDirichletBoundary, i, j, k, kᶠ, grid, auxiliary, fields, Δt)
    conductance = column_boundary_temperature_conductance(i, j, kᶠ, k, grid, auxiliary)
    TE = @inbounds fields.temperature_energy_derivative[i, j, k]
    return Δt * conductance * TE / Δzᶜᶜᶜ(i, j, k, grid)
end

@inline function column_boundary_energy_flux(bc, ext, i, j, k, kᶠ, grid, auxiliary, fields, relation, clock, model_fields, Δt)
    T = @inbounds fields.temperature[i, j, k]
    return - getflux(ext, i, j, grid, T, clock, model_fields)
end

@inline function column_boundary_energy_flux(bc::ColumnDirichletBoundary, ext, i, j, k, kᶠ, grid, auxiliary, fields, relation, clock, model_fields, Δt)
    conductance = column_boundary_temperature_conductance(i, j, kᶠ, k, grid, auxiliary)
    T  = @inbounds fields.temperature[i, j, k]
    E  = @inbounds fields.internal_energy[i, j, k]
    TE = @inbounds fields.temperature_energy_derivative[i, j, k]
    Tᶠ = bottom_temperature(i, j, grid, bc, relation.phase_transitions, model_fields)
    F  = conductance * (Tᶠ - T + TE * E)

    if kᶠ == 1 # base: conduction only, the ocean heat flux goes to melting or freezing the interface
        return - F
    else       # top
        return F - getflux(ext, i, j, grid, Tᶠ, clock, model_fields)
    end
end

# The surface flux -Qᵘ(Tₛ) is capped at the energy that completely melts the top cell at the start of the step.
@inline function melting_limited_surface_flux(ext, i, j, k, grid, auxiliary, fields, relation, clock, model_fields, Δt)
    Δz = Δzᶜᶜᶜ(i, j, k, grid)
    E⁰ = @inbounds auxiliary.surface_start_energy[i, j, 1]
    S  = @inbounds fields.bulk_salinity[i, j, k]
    Tₛ = @inbounds auxiliary.surface_temperature[i, j, 1]
    requested = - getflux(ext, i, j, grid, Tₛ, clock, model_fields)
    available = column_energy_to_complete_melt(relation, E⁰, S, Δz) / Δt
    applied = min(requested, max(available, zero(available)))
    return applied, requested
end

@inline function column_boundary_energy_flux(::MeltingConstrainedFluxBalance, ext, i, j, k, kᶠ, grid, auxiliary, fields, relation, clock, model_fields, Δt)
    applied, requested = melting_limited_surface_flux(ext, i, j, k, grid, auxiliary, fields, relation, clock, model_fields, Δt)
    return applied
end

@inline column_surface_stefan_residual_flux(bc, ext, i, j, k, grid, auxiliary, fields, relation, clock, model_fields, Δt) = zero(eltype(grid))

@inline function column_surface_stefan_residual_flux(::MeltingConstrainedFluxBalance, ext, i, j, k, grid, auxiliary, fields, relation, clock, model_fields, Δt)
    applied, requested = melting_limited_surface_flux(ext, i, j, k, grid, auxiliary, fields, relation, clock, model_fields, Δt)
    return applied - requested
end
