#####
##### Boundary contributions to the column energy solve at the boundary face kᶠ (1 at the base, Nz + 1 at the top) of
##### cell k. Every flux is upward-positive, like `getflux`, so the energy of cell k changes at the rate
##### (Fₖ - Fₖ₊₁) / Δzₖ. Dirichlet boundaries add an implicit conductance and a conductive flux.
#####

@inline column_boundary_energy_factor(bc, i, j, k, kᶠ, grid, auxiliary, fields, Δt) = zero(Δt)

@inline function column_boundary_energy_factor(bc::ColumnDirichletBoundary, i, j, k, kᶠ, grid, auxiliary, fields, Δt)
    conductance = column_boundary_temperature_conductance(i, j, kᶠ, k, grid, auxiliary)
    ∂E_T = @inbounds fields.temperature_energy_derivative[i, j, k]
    return Δt * conductance * ∂E_T / Δzᶜᶜᶜ(i, j, k, grid)
end

@inline function column_boundary_energy_flux(bc, ext, i, j, k, kᶠ, grid, auxiliary, fields, relation, clock, model_fields, Δt)
    T = @inbounds fields.temperature[i, j, k]
    return getflux(ext, i, j, grid, T, clock, model_fields)
end

@inline function column_boundary_energy_flux(bc::ColumnDirichletBoundary, ext, i, j, k, kᶠ, grid, auxiliary, fields, relation, clock, model_fields, Δt)
    conductance = column_boundary_temperature_conductance(i, j, kᶠ, k, grid, auxiliary)
    T    = @inbounds fields.temperature[i, j, k]
    E    = @inbounds fields.internal_energy[i, j, k]
    ∂E_T = @inbounds fields.temperature_energy_derivative[i, j, k]
    Tᶠ   = bottom_temperature(i, j, grid, bc, relation.phase_transitions, model_fields)
    F    = conductance * (Tᶠ - T + ∂E_T * E)
    Q    = getflux(ext, i, j, grid, Tᶠ, clock, model_fields)

    # The base only conducts: the ocean heat flux melts or freezes the interface.
    return ifelse(kᶠ == 1, F, Q - F)
end

# The surface heating -Qᵘ(Tₛ) is capped at the energy that completely melts the top cell at the start of the step.
@inline function melting_limited_surface_flux(ext, i, j, k, grid, auxiliary, fields, relation, clock, model_fields, Δt)
    Δz = Δzᶜᶜᶜ(i, j, k, grid)
    E⁰ = @inbounds auxiliary.start_energy[i, j, k]
    S  = @inbounds fields.bulk_salinity[i, j, k]
    Tₛ = @inbounds auxiliary.surface_temperature[i, j, 1]
    requested = getflux(ext, i, j, grid, Tₛ, clock, model_fields)
    available = column_energy_to_complete_melt(relation, E⁰, S, Δz) / Δt
    applied = max(requested, - max(available, zero(available)))
    return applied, requested
end

@inline function column_boundary_energy_flux(::MeltingConstrainedFluxBalance, ext, i, j, k, kᶠ, grid, auxiliary, fields, relation, clock, model_fields, Δt)
    applied, requested = melting_limited_surface_flux(ext, i, j, k, grid, auxiliary, fields, relation, clock, model_fields, Δt)
    return applied
end

@inline column_surface_stefan_residual_flux(bc, ext, i, j, k, grid, auxiliary, fields, relation, clock, model_fields, Δt) = zero(eltype(grid))

@inline function column_surface_stefan_residual_flux(::MeltingConstrainedFluxBalance, ext, i, j, k, grid, auxiliary, fields, relation, clock, model_fields, Δt)
    applied, requested = melting_limited_surface_flux(ext, i, j, k, grid, auxiliary, fields, relation, clock, model_fields, Δt)
    return requested - applied
end
