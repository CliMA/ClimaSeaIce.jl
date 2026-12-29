# Conduction through the column's bottom and top faces comes from the boundary conditions, so the interior terms
# vanish there, as in Oceananigans' implicit vertical diffusion.
@inline interior_column_face(kᶠ, grid, value) = ifelse((kᶠ > 1) & (kᶠ <= size(grid, 3)), value, zero(value))

# Row k of a tridiagonal system, or an identity row that keeps `fixed_value` in an inactive cell. `lower` is row k+1's
# coefficient of cell k, as in Oceananigans' BatchedTridiagonalSolver.
@inline function store_tridiagonal_row!(i, j, k, auxiliary, active, diagonal, lower, upper, rhs, fixed_value)
    d, l, u, r = ifelse(active, (diagonal, -lower, -upper, rhs), (one(diagonal), zero(lower), zero(upper), fixed_value))
    @inbounds begin
        auxiliary.diagonal[i, j, k] = d
        auxiliary.lower_diagonal[i, j, k] = l
        auxiliary.upper_diagonal[i, j, k] = u
        auxiliary.rhs[i, j, k] = r
    end
    return nothing
end

# Conduction through face kᶠ, implicit in the energy of cell kⁿ: K ∂E_T of that cell, plus the energy diffusivity.
@inline function column_energy_diffusion_factor(i, j, kᶜ, kᶠ, kⁿ, grid, auxiliary, fields, κE, Δt)
    @inbounds D = auxiliary.thermal_conductivity[i, j, kᶠ] * fields.temperature_energy_derivative[i, j, kⁿ] + κE
    return diffusion_factor(i, j, kᶜ, kᶠ, grid, D, Δt)
end

# Explicit part of the conductive flux -K ∂z T through an interior face, with T linearized cell by cell in E.
@inline function column_affine_conductive_flux(i, j, kᶠ, grid, auxiliary, fields)
    @inbounds begin
        kᵇ, kᵗ = max(kᶠ - 1, 1), min(kᶠ, size(grid, 3))
        T    = fields.temperature
        E    = fields.internal_energy
        ∂E_T = fields.temperature_energy_derivative
        K    = auxiliary.thermal_conductivity[i, j, kᶠ]
        return - K * ((T[i, j, kᵗ] - ∂E_T[i, j, kᵗ] * E[i, j, kᵗ]) -
                      (T[i, j, kᵇ] - ∂E_T[i, j, kᵇ] * E[i, j, kᵇ])) / Δzᶜᶜᶠ(i, j, kᶠ, grid)
    end
end

# Heat flux through face kᶠ: the boundary conditions on the column's bottom and top faces, conduction in between.
@inline function column_face_energy_flux(i, j, kᶠ, grid, bcs, Qe, auxiliary, fields, relation, clock, model_fields, Δt)
    Nz = size(grid, 3)
    Fᵇ = column_boundary_energy_flux(bcs.bottom, Qe.bottom, i, j, 1, 1, grid, auxiliary, fields, relation, clock, model_fields, Δt)
    Fᵗ = column_boundary_energy_flux(bcs.top, Qe.top, i, j, Nz, Nz+1, grid, auxiliary, fields, relation, clock, model_fields, Δt)
    return ifelse(kᶠ == 1, Fᵇ, ifelse(kᶠ == Nz + 1, Fᵗ, column_affine_conductive_flux(i, j, kᶠ, grid, auxiliary, fields)))
end

@kernel function _assemble_column_energy_system!(auxiliary, fields, E⁰, grid, heat_boundary_conditions, external_heat_fluxes,
                                                 energy_transport, relation, consolidation_thickness, clock, model_fields, Δt)
    i, j, k = @index(Global, NTuple)
    Nz = size(grid, 3)
    bcs = heat_boundary_conditions
    Qe = external_heat_fluxes
    κE = energy_transport.diffusivity
    I = auxiliary.shortwave_flux
    kᵘ = min(Nz, k+1)

    # Implicit conduction through the bottom face k and the top face k+1 of cell k: the factors of its own energy, and
    # of the neighbours' energies in the off-diagonals.
    bottom_self = interior_column_face(k,   grid, column_energy_diffusion_factor(i, j, k,  k,   k,  grid, auxiliary, fields, κE, Δt))
    top_self    = interior_column_face(k+1, grid, column_energy_diffusion_factor(i, j, k,  k+1, k,  grid, auxiliary, fields, κE, Δt))
    upper       = interior_column_face(k+1, grid, column_energy_diffusion_factor(i, j, k,  k+1, kᵘ, grid, auxiliary, fields, κE, Δt))
    lower       = interior_column_face(k+1, grid, column_energy_diffusion_factor(i, j, kᵘ, k+1, k,  grid, auxiliary, fields, κE, Δt))

    bottom_factor = column_boundary_energy_factor(bcs.bottom, Qe.bottom, i, j, k, 1, grid, auxiliary, fields, clock, model_fields, Δt)
    top_factor    = column_boundary_energy_factor(bcs.top, Qe.top, i, j, k, Nz+1, grid, auxiliary, fields, clock, model_fields, Δt)
    diagonal = 1 + bottom_self + top_self + ifelse(k == 1, bottom_factor, zero(Δt)) + ifelse(k == Nz, top_factor, zero(Δt))

    Fᵇ = column_face_energy_flux(i, j, k,   grid, bcs, Qe, auxiliary, fields, relation, clock, model_fields, Δt)
    Fᵗ = column_face_energy_flux(i, j, k+1, grid, bcs, Qe, auxiliary, fields, relation, clock, model_fields, Δt)
    flux_tendency = @inbounds (Fᵇ + I[i, j, k] - Fᵗ - I[i, j, k+1]) / Δzᶜᶜᶜ(i, j, k, grid)

    # Conservative moving-grid balance: Jⁿ⁺¹ Δr Eⁿ⁺¹ = Jⁿ Δr Eⁿ + δzᵤ Eᵘᵖᵤ - δzₗ Eᵘᵖₗ + Δt (Fₗ - Fᵤ)
    Eᵇ = moving_bottom_boundary_value(bcs.bottom, i, j, grid, fields, relation, model_fields, @inbounds(E⁰[i, j, 1]))
    moving_tendency = (moving_face_displacement_flux(i, j, k+1, grid, E⁰, Eᵇ) -
                       moving_face_displacement_flux(i, j, k, grid, E⁰, Eᵇ)) / Δzᶜᶜᶜ(i, j, k, grid)
    rhs = @inbounds previous_to_current_column_metric_ratio(i, j, k, grid) * E⁰[i, j, k] + moving_tendency + Δt * flux_tendency

    # Columns thinner than the consolidation thickness take the basal-reservoir state, capped at melting.
    @inbounds begin
        S = fields.bulk_salinity[i, j, k]
        Tₘ = melting_temperature(relation.phase_transitions.liquidus, S)
        reservoir_temperature = min(column_bottom_reference_temperature(bcs.bottom, i, j, grid, fields, relation, model_fields), Tₘ)
        reservoir_energy = internal_energy(relation, reservoir_temperature, S)
        consolidated = column_consolidated(column_height(i, j, grid), consolidation_thickness[i, j, 1])
    end

    store_tridiagonal_row!(i, j, k, auxiliary, consolidated, diagonal, lower, upper, rhs, reservoir_energy)
end

"""
    assemble_column_energy_system!(thermodynamics, external_heat_fluxes, clock, model_fields, consolidation_thickness, Δt;
                                   initial_energy = thermodynamics.fields.internal_energy)

Assemble the tridiagonal backward-Euler system of one internal-energy step from `initial_energy`, linearized about the
current internal energy. Columns thinner than `consolidation_thickness` take the basal-reservoir state capped at the
local melting temperature.
"""
function assemble_column_energy_system!(thermodynamics::ColumnEnergyThermodynamics, external_heat_fluxes, clock, model_fields,
                                        consolidation_thickness, Δt; initial_energy = thermodynamics.fields.internal_energy)
    grid = thermodynamics.fields.internal_energy.grid
    launch!(architecture(grid), grid, :xyz, _assemble_column_energy_system!,
            thermodynamics.auxiliary, thermodynamics.fields, initial_energy, grid, thermodynamics.heat_boundary_conditions,
            external_heat_fluxes, thermodynamics.energy_transport, thermodynamics.relation, consolidation_thickness,
            clock, model_fields, Δt)
    return nothing
end

# Residual of the assembled system at the current energy, normalized by its tolerance and stored in `auxiliary.rhs`.
@kernel function _column_energy_residual!(auxiliary, E, E⁰, grid, relative_tolerance)
    i, j, k = @index(Global, NTuple)
    Nz = size(grid, 3)
    FT = eltype(grid)

    @inbounds begin
        lower    = ifelse(k > 1, auxiliary.lower_diagonal[i, j, max(1, k-1)] * E[i, j, max(1, k-1)], zero(FT))
        upper    = ifelse(k < Nz, auxiliary.upper_diagonal[i, j, k] * E[i, j, min(Nz, k+1)], zero(FT))
        diagonal = auxiliary.diagonal[i, j, k] * E[i, j, k]
        rhs      = auxiliary.rhs[i, j, k]
        scale    = max(1, abs(E[i, j, k] - E⁰[i, j, k]))
        tolerance = max(relative_tolerance * scale, 4eps(FT) * (abs(diagonal) + abs(lower) + abs(upper) + abs(rhs)))
        residual = abs(diagonal + lower + upper - rhs) / tolerance
        auxiliary.rhs[i, j, k] = ifelse(immersed_cell(i, j, k, grid), zero(residual), residual)
    end
end

@kernel function _assemble_column_salinity_system!(auxiliary, fields, grid, κS, Δt)
    i, j, k = @index(Global, NTuple)
    Nz = size(grid, 3)
    S = fields.bulk_salinity
    kᵘ = min(Nz, k+1)

    bottom = interior_column_face(k,   grid, diffusion_factor(i, j, k,  k,   grid, κS, Δt))
    top    = interior_column_face(k+1, grid, diffusion_factor(i, j, k,  k+1, grid, κS, Δt))
    lower  = interior_column_face(k+1, grid, diffusion_factor(i, j, kᵘ, k+1, grid, κS, Δt))

    Sᵇ = @inbounds S[i, j, 1]
    moving_tendency = (moving_face_displacement_flux(i, j, k+1, grid, S, Sᵇ) -
                       moving_face_displacement_flux(i, j, k, grid, S, Sᵇ)) / Δzᶜᶜᶜ(i, j, k, grid)

    @inbounds begin
        rhs = previous_to_current_column_metric_ratio(i, j, k, grid) * S[i, j, k] + moving_tendency
        active = column_height(i, j, grid) > 0
        store_tridiagonal_row!(i, j, k, auxiliary, active, 1 + bottom + top, lower, top, rhs, S[i, j, k])
    end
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
column_salinity_time_step!(thermodynamics::ColumnEnergyThermodynamics, Δt) = column_salinity_time_step!(thermodynamics, thermodynamics.salinity_closure, Δt)
column_salinity_time_step!(thermodynamics, ::PrescribedBulkSalinity, Δt) = nothing

function column_salinity_time_step!(thermodynamics, ::PrognosticBulkSalinity, Δt)
    assemble_column_salinity_system!(thermodynamics, Δt)
    solve!(thermodynamics.fields.bulk_salinity, thermodynamics.solver, thermodynamics.auxiliary.rhs)
    compute_column_thermodynamic_diagnostics!(thermodynamics)
    return nothing
end
