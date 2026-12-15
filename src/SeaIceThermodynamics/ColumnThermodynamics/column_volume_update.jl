"""
    column_stefan_thickness_change(phase_transitions, sea_ice_density, residual_energy_flux, Δt)

Return the Stefan thickness change `Δt Q / (ρᵢ ℒ)` implied by a residual interface energy flux `Q`, positive for growth.
"""
@inline column_stefan_thickness_change(𝒫, ρᵢ, Q, Δt) = Δt * Q / (ρᵢ * 𝒫.reference_latent_heat)

# Upward-positive basal Stefan flux. A Dirichlet base grows ice from the conductive minus the ocean heat flux.
@inline column_basal_stefan_flux(boundary, ext, fields, auxiliary, grid, relation, clock, model_fields, i, j) = zero(eltype(grid))

@inline function column_basal_stefan_flux(boundary::ColumnDirichletBoundary, ext, fields, auxiliary, grid, relation, clock, model_fields, i, j)
    conductance = column_boundary_temperature_conductance(i, j, 1, 1, grid, auxiliary)
    T₁ = @inbounds fields.temperature[i, j, 1]
    Tᵇ = bottom_temperature(i, j, grid, boundary, relation.phase_transitions, model_fields)
    Qᵇ = getflux(ext, i, j, grid, Tᵇ, clock, model_fields)
    return conductance * (Tᵇ - T₁) - Qᵇ
end

# Unconsolidated (single-layer slab) top heat loss; a Dirichlet top adds the single-layer conduction k/h (Tᵇ − Tᵗ).
@inline column_unconsolidated_top_flux(bc, ext, conductivity, Tᵇ, h, i, j, grid, fields, relation, clock, model_fields) = getflux(ext, i, j, grid, Tᵇ, clock, model_fields)

@inline function column_unconsolidated_top_flux(bc::ColumnDirichletBoundary, ext, conductivity, Tᵇ, h, i, j, grid, fields, relation, clock, model_fields)
    Tᵗ = bottom_temperature(i, j, grid, bc, relation.phase_transitions, model_fields)
    k  = ice_thermal_conductivity(conductivity, Tᵗ, @inbounds(fields.bulk_salinity[i, j, 1]))
    Qi = ifelse(h ≤ zero(h), zero(h), k / h * (Tᵇ - Tᵗ))
    return Qi + getflux(ext, i, j, grid, Tᵗ, clock, model_fields)
end

@kernel function _column_stefan_volume_update!(ice_thickness, ice_concentration, consolidation_thickness, sea_ice_density,
                                               sublimation, mass_fluxes, phase_transitions, z, fields, auxiliary, grid,
                                               heat_boundary_conditions, external_heat_fluxes, relation, conductivity,
                                               clock, model_fields, Δt)
    i, j = @index(Global, NTuple)
    Nz = size(grid, 3)
    bcs = heat_boundary_conditions
    Qe = external_heat_fluxes

    @inbounds begin
        hⁿ = ice_thickness[i, j, 1]
        ℵⁿ = ice_concentration[i, j, 1]
        hᶜ = consolidation_thickness[i, j, 1]
        ρᵢ = sea_ice_density[i, j, 1]
        Jᵛ = sublimation[i, j, 1] # per unit ice area

        z.zᵗ⁻[i, j, 1] = z.zᵗⁿ[i, j, 1]
        z.zᵇ⁻[i, j, 1] = z.zᵇⁿ[i, j, 1]

        if hⁿ ≥ hᶜ # consolidated: Stefan growth and melt at both interfaces
            Qᵇ = column_basal_stefan_flux(bcs.bottom, Qe.bottom, fields, auxiliary, grid, relation, clock, model_fields, i, j)
            Qˢ = column_surface_stefan_residual_flux(bcs.top, Qe.top, i, j, Nz, grid, auxiliary, fields, relation, clock, model_fields, Δt)
            δhᵇ = column_stefan_thickness_change(phase_transitions, ρᵢ, Qᵇ, Δt)
            δhˢ = column_stefan_thickness_change(phase_transitions, ρᵢ, Qˢ, Δt)
        else       # unconsolidated: single-layer slab balance, growing at the base
            Tᵇ = column_bottom_reference_temperature(bcs.bottom, i, j, grid, fields, relation, model_fields)
            ℰ  = ρᵢ * latent_heat(phase_transitions, Tᵇ)
            Qᵘ = column_unconsolidated_top_flux(bcs.top, Qe.top, conductivity, Tᵇ, hⁿ, i, j, grid, fields, relation, clock, model_fields)
            Qᵇ = getflux(Qe.bottom, i, j, grid, Tᵇ, clock, model_fields)
            δhᵇ = Δt * (Qᵘ - Qᵇ) / ℰ
            δhˢ = zero(δhᵇ)
        end

        δhˢ -= Δt * ℵⁿ * Jᵛ / ρᵢ
        δh = δhᵇ + δhˢ

        h⁺, ℵ⁺ = ice_volume_update(ProportionalEvolution(), δh / Δt, hⁿ, ℵⁿ, hᶜ, Δt)

        # The interfaces share the thickness change h⁺ - hⁿ in proportion to their volume changes δhˢ and δhᵇ.
        f = ifelse(δh == 0, zero(δh), (h⁺ - hⁿ) / δh)

        # An ice-free column keeps its previous height so that Δz never vanishes.
        H = ifelse(h⁺ > 0, h⁺, z.zᵗ⁻[i, j, 1] - z.zᵇ⁻[i, j, 1])
        z.zᵗⁿ[i, j, 1] = z.zᵗ⁻[i, j, 1] + f * δhˢ
        z.zᵇⁿ[i, j, 1] = z.zᵗⁿ[i, j, 1] - H

        ice_thickness[i, j, 1] = h⁺
        ice_concentration[i, j, 1] = ℵ⁺

        mass_fluxes.thermodynamics.ice[i, j, 1] = ρᵢ * (h⁺ * ℵ⁺ - hⁿ * ℵⁿ) / Δt
        mass_fluxes.thermodynamics.snow[i, j, 1] = 0
        mass_fluxes.intercepted_snowfall[i, j, 1] = 0
        mass_fluxes.sublimation[i, j, 1] = Jᵛ * ℵⁿ
    end
end

function column_stefan_volume_update!(thermodynamics::ColumnEnergyThermodynamics, model, external_heat_fluxes, Δt)
    grid = thermodynamics.fields.internal_energy.grid
    launch!(architecture(grid), grid, :xy, _column_stefan_volume_update!,
            model.ice_thickness, model.ice_concentration, model.ice_consolidation_thickness, model.sea_ice_density,
            model.sublimation, model.mass_fluxes, model.phase_transitions, sea_ice_discretization(grid),
            thermodynamics.fields, thermodynamics.auxiliary, grid,
            thermodynamics.heat_boundary_conditions, external_heat_fluxes, thermodynamics.relation,
            thermodynamics.energy_transport.conductivity, model.clock, fields(model), Δt)
    return nothing
end
