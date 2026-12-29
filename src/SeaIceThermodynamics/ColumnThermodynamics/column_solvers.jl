@inline function store_tridiagonal_row!(auxiliary, i, j, k, Nz, left_factor, right_factor, boundary_factor)
    @inbounds begin
        auxiliary.diagonal[i, j, k] = 1 + left_factor + right_factor + boundary_factor
        k > 1 && (auxiliary.lower_diagonal[i, j, k-1] = -left_factor)
        auxiliary.upper_diagonal[i, j, k] = -right_factor
        k == Nz && (auxiliary.lower_diagonal[i, j, k] = zero(left_factor))
    end
end

@kernel function _assemble_column_energy_system!(auxiliary, fields, grid, heat_boundary_conditions, external_heat_fluxes, relation, consolidation_thickness, clock, model_fields, Δt)
    i, j, k = @index(Global, NTuple)
    Nz = size(grid, 3)
    bcs = heat_boundary_conditions
    Qe = external_heat_fluxes

    @inbounds begin
        if column_consolidated(consolidation_thickness, grid, i, j) # consolidated: backward-Euler row
            D = auxiliary.effective_energy_diffusivity
            C = auxiliary.salinity_coupling_diffusivity
            I = auxiliary.shortwave_flux
            S = fields.bulk_salinity
            E = fields.internal_energy

            left_factor  = k == 1  ? zero(Δt) : diffusion_factor(i, j, k, k, grid, D, Δt)
            right_factor = k == Nz ? zero(Δt) : diffusion_factor(i, j, k, k+1, grid, D, Δt)

            boundary_factor = zero(Δt)
            k == 1  && (boundary_factor += column_boundary_energy_factor(bcs.bottom, i, j, k, 1, grid, auxiliary, fields, Δt))
            k == Nz && (boundary_factor += column_boundary_energy_factor(bcs.top, i, j, k, Nz+1, grid, auxiliary, fields, Δt))

            store_tridiagonal_row!(auxiliary, i, j, k, Nz, left_factor, right_factor, boundary_factor)

            left_flux = k == 1 ? column_boundary_energy_flux(bcs.bottom, Qe.bottom, i, j, k, 1, grid, auxiliary, fields, relation, clock, model_fields, Δt) :
                                 salinity_coupling_flux(i, j, k, grid, C, S)

            right_flux = k == Nz ? column_boundary_energy_flux(bcs.top, Qe.top, i, j, k, Nz+1, grid, auxiliary, fields, relation, clock, model_fields, Δt) :
                                   salinity_coupling_flux(i, j, k+1, grid, C, S)

            flux_tendency = (left_flux + I[i, j, k] - right_flux - I[i, j, k+1]) / Δzᶜᶜᶜ(i, j, k, grid)

            # Conservative moving-grid balance: Jⁿ⁺¹ Δr Eⁿ⁺¹ = Jⁿ Δr Eⁿ + δzᵤ Eᵘᵖᵤ - δzₗ Eᵘᵖₗ + Δt (Fₗ - Fᵤ)
            Eᵇ = moving_bottom_boundary_value(bcs.bottom, i, j, grid, fields, relation, model_fields)
            moving_tendency = (moving_face_displacement_flux(i, j, k+1, grid, E, Eᵇ) -
                               moving_face_displacement_flux(i, j, k, grid, E, Eᵇ)) / Δzᶜᶜᶜ(i, j, k, grid)

            auxiliary.rhs[i, j, k] = previous_to_current_column_metric_ratio(i, j, k, grid) * E[i, j, k] + moving_tendency + Δt * flux_tendency
        else # unconsolidated: identity row, the internal energy is held
            store_tridiagonal_row!(auxiliary, i, j, k, Nz, zero(Δt), zero(Δt), zero(Δt))
            auxiliary.rhs[i, j, k] = fields.internal_energy[i, j, k]
        end
    end
end

"""
    assemble_column_energy_system!(thermodynamics, external_heat_fluxes, clock, model_fields, consolidation_thickness, Δt)

Assemble the tridiagonal backward-Euler system of one internal-energy step. Columns thinner than
`consolidation_thickness` get an identity row.
"""
function assemble_column_energy_system!(thermodynamics::ColumnEnergyThermodynamics, external_heat_fluxes, clock, model_fields, consolidation_thickness, Δt)
    grid = thermodynamics.fields.internal_energy.grid
    launch!(architecture(grid), grid, :xyz, _assemble_column_energy_system!,
            thermodynamics.auxiliary, thermodynamics.fields, grid, thermodynamics.heat_boundary_conditions,
            external_heat_fluxes, thermodynamics.relation, consolidation_thickness, clock, model_fields, Δt)
    return nothing
end

#####
##### Surface temperature of a `MeltingConstrainedFluxBalance` top: the massless-surface balance
##### Qᵘ(Tₛ) = conductance (Tᵗ − Tₛ), where Tᵗ is the top-cell temperature, capped at melting.
#####

@inline function column_surface_temperature_balance(i, j, grid, Tₛ⁻, conductance, Tᵗ, external_flux, clock, model_fields)
    FT = eltype(grid)
    conductance > eps(FT) || return Tₛ⁻
    balance(T) = getflux(external_flux, i, j, grid, T, clock, model_fields) - conductance * (Tᵗ - T)
    return find_zero(balance, SecantMethod{FT}(Tₛ⁻ + one(FT), Tₛ⁻), CompactSolution()).root
end

@kernel function _update_column_surface_temperature!(auxiliary, fields, grid, external_flux, relation, clock, model_fields)
    i, j = @index(Global, NTuple)
    Nz = size(grid, 3)

    @inbounds begin
        conductance = column_boundary_temperature_conductance(i, j, Nz+1, Nz, grid, auxiliary)
        Tₘ  = melting_temperature(relation.phase_transitions.liquidus, fields.bulk_salinity[i, j, Nz])
        Tₛ⁻ = auxiliary.surface_temperature[i, j, 1]
        Tₛ  = column_surface_temperature_balance(i, j, grid, Tₛ⁻, conductance, fields.temperature[i, j, Nz],
                                                 external_flux, clock, model_fields)
        Tₛ  = min(Tₛ, Tₘ)

        auxiliary.surface_temperature[i, j, 1] = Tₛ
        auxiliary.surface_temperature_change[i, j, 1] = abs(Tₛ - Tₛ⁻)
    end
end

"""
    update_column_surface_temperature!(thermodynamics, external_flux, clock, model_fields)

Solve the massless-surface balance for the surface temperature, capped at the melting temperature of the top cell,
and store the magnitude of its change in `auxiliary.surface_temperature_change`.
"""
function update_column_surface_temperature!(thermodynamics::ColumnEnergyThermodynamics, external_flux, clock, model_fields)
    grid = thermodynamics.fields.internal_energy.grid
    launch!(architecture(grid), grid, :xy, _update_column_surface_temperature!, thermodynamics.auxiliary, thermodynamics.fields, grid,
            external_flux, thermodynamics.relation, clock, model_fields)
    return nothing
end

@kernel function _assemble_column_salinity_system!(auxiliary, fields, grid, κS, Δt)
    i, j, k = @index(Global, NTuple)
    Nz = size(grid, 3)
    S = fields.bulk_salinity

    left_factor  = k == 1  ? zero(Δt) : diffusion_factor(i, j, k, k, grid, κS, Δt)
    right_factor = k == Nz ? zero(Δt) : diffusion_factor(i, j, k, k+1, grid, κS, Δt)
    store_tridiagonal_row!(auxiliary, i, j, k, Nz, left_factor, right_factor, zero(Δt))

    Sᵇ = @inbounds S[i, j, 1]
    moving_tendency = (moving_face_displacement_flux(i, j, k+1, grid, S, Sᵇ) -
                       moving_face_displacement_flux(i, j, k, grid, S, Sᵇ)) / Δzᶜᶜᶜ(i, j, k, grid)

    @inbounds auxiliary.rhs[i, j, k] = previous_to_current_column_metric_ratio(i, j, k, grid) * S[i, j, k] + moving_tendency
end

"""
    assemble_column_salinity_system!(thermodynamics, Δt)

Assemble the tridiagonal backward-Euler system of one closed-boundary bulk-salinity diffusion step.
"""
function assemble_column_salinity_system!(thermodynamics::ColumnEnergyThermodynamics, Δt)
    grid = thermodynamics.fields.bulk_salinity.grid
    κS = salinity_diffusivity(thermodynamics.salinity_transport)
    launch!(architecture(grid), grid, :xyz, _assemble_column_salinity_system!, thermodynamics.auxiliary, thermodynamics.fields, grid, κS, Δt)
    return nothing
end

"""
    column_salinity_time_step!(thermodynamics, Δt)

Advance the prognostic bulk salinity by one conservative moving-grid diffusion step. Prescribed salinity is left unchanged.
"""
function column_salinity_time_step!(thermodynamics::ColumnEnergyThermodynamics, Δt)
    thermodynamics.salinity_closure isa PrognosticBulkSalinity || return nothing
    assemble_column_salinity_system!(thermodynamics, Δt)
    solve!(thermodynamics.fields.bulk_salinity, thermodynamics.solver, thermodynamics.auxiliary.rhs)
    compute_column_thermodynamic_diagnostics!(thermodynamics)
    return nothing
end
