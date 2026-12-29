# The bottom flux is cached so that a stateful external flux is evaluated once per step.
@kernel function _cache_column_bottom_external_flux!(Qᵇ, fields, grid, Qe, clock, model_fields)
    i, j = @index(Global, NTuple)
    @inbounds Qᵇ[i, j, 1] = getflux(Qe, i, j, grid, fields.temperature[i, j, 1], clock, model_fields)
end

"""
    cached_external_heat_fluxes(thermodynamics, external_heat_fluxes, clock, model_fields)

Return `external_heat_fluxes` with the bottom flux evaluated once per step, at the bottom-cell temperature.
"""
function cached_external_heat_fluxes(th::ColumnEnergyThermodynamics, Qe, clock, model_fields)
    grid = th.fields.internal_energy.grid
    cache = th.auxiliary.bottom_external_flux
    launch!(architecture(grid), grid, :xy, _cache_column_bottom_external_flux!, cache, th.fields, grid, Qe.bottom, clock, model_fields)
    return (top = Qe.top, bottom = cached_column_bottom_flux(Qe.bottom, cache))
end

@inline cached_column_bottom_flux(bottom, cache) = cache
@inline cached_column_bottom_flux(bottom::ColumnBasalHeatFlux, cache) = ColumnBasalHeatFlux(cache, bottom.interface_cell, bottom.frazil)

# Without a snow layer the surface budget sees zero snow thickness, so the placeholder properties never enter it.
column_surface_snow(thermodynamics, ::Nothing) = (thickness = ZeroField(), density = 1, conductivity = 1, latent_heat = 1,
                                                  itd_shape = nothing, temperature = thermodynamics.auxiliary.surface_temperature)
column_surface_snow(thermodynamics, snow) = snow

# Only a melting-constrained top solves a surface budget.
update_column_surface_fluxes!(top_boundary, thermodynamics, external_flux, clock, model_fields, Δt; snow = nothing,
                              consolidation_thickness = ZeroField()) = nothing

function update_column_surface_fluxes!(::MeltingConstrainedFluxBalance, thermodynamics, external_flux, clock, model_fields, Δt;
                                       snow = nothing, consolidation_thickness = ZeroField())
    grid = thermodynamics.fields.internal_energy.grid
    launch!(architecture(grid), grid, :xy, _update_column_surface_fluxes!, thermodynamics.auxiliary,
            thermodynamics.fields, grid, external_flux, thermodynamics.relation, thermodynamics.heat_boundary_conditions,
            consolidation_thickness, column_surface_snow(thermodynamics, snow), clock, model_fields, Δt)
    return nothing
end

function update_column_energy_state!(top_boundary, thermodynamics, external_heat_fluxes, clock, model_fields, consolidation_thickness, Δt, snow)
    E⁰ = thermodynamics.auxiliary.start_energy
    compute_column_thermodynamic_diagnostics!(thermodynamics)
    compute_column_transport_coefficients!(thermodynamics)
    update_column_surface_fluxes!(top_boundary, thermodynamics, external_heat_fluxes.top, clock, model_fields, Δt; snow, consolidation_thickness)
    assemble_column_energy_system!(thermodynamics, external_heat_fluxes, clock, model_fields, consolidation_thickness, Δt; initial_energy = E⁰)
    return nothing
end

"""
    column_surface_energy_solve!(top_boundary, thermodynamics, external_heat_fluxes, clock, model_fields,
                                 consolidation_thickness, Δt; snow = nothing)

Solve the backward-Euler energy step from the start-of-step internal energy, iterating the conductivities, the
linearized boundary fluxes, and the surface balance with relaxation until the energy and surface residuals fall below
the tolerances of `thermodynamics.nonlinear_solver`. Throws an error if the iteration does not converge.
"""
function column_surface_energy_solve!(top_boundary, thermodynamics::ColumnEnergyThermodynamics,
                                      external_heat_fluxes, clock, model_fields, consolidation_thickness, Δt; snow = nothing)
    grid = thermodynamics.fields.internal_energy.grid
    auxiliary = thermodynamics.auxiliary
    options = thermodynamics.nonlinear_solver
    E  = thermodynamics.fields.internal_energy
    E⁰ = auxiliary.start_energy
    E⁻ = auxiliary.previous_energy
    energy_residual = Inf
    surface_residual = Inf

    parent(E⁰) .= parent(E)

    for iteration in 1:options.maximum_iterations
        parent(E⁻) .= parent(E)
        update_column_energy_state!(top_boundary, thermodynamics, external_heat_fluxes, clock, model_fields, consolidation_thickness, Δt, snow)
        solve!(E, thermodynamics.solver, auxiliary.rhs)

        update_column_energy_state!(top_boundary, thermodynamics, external_heat_fluxes, clock, model_fields, consolidation_thickness, Δt, snow)
        launch!(architecture(grid), grid, :xyz, _column_energy_residual!, auxiliary, E, E⁰, grid, options.relative_tolerance)
        energy_residual = maximum(interior(auxiliary.rhs))
        surface_residual = maximum(interior(auxiliary.surface_fluxes.residual))
        isfinite(energy_residual) && isfinite(surface_residual) || error("Column energy/surface solve produced a nonfinite residual.")
        energy_residual <= 1 && surface_residual <= 1 && return nothing

        parent(E) .= parent(E⁻) .+ options.relaxation .* (parent(E) .- parent(E⁻))
    end

    error("Column energy/surface solve did not converge within $(options.maximum_iterations) iterations " *
          "(energy residual $energy_residual, normalized surface residual $surface_residual).")
end

function column_energy_time_step!(thermodynamics::ColumnEnergyThermodynamics, external_heat_fluxes, clock, model_fields,
                                  consolidation_thickness, Δt; snow = nothing)
    fill_halo_regions!((thermodynamics.fields.internal_energy, thermodynamics.fields.bulk_salinity), clock, model_fields)
    column_salinity_time_step!(thermodynamics, Δt)
    compute_column_shortwave_flux!(thermodynamics)
    column_surface_energy_solve!(thermodynamics.heat_boundary_conditions.top, thermodynamics, external_heat_fluxes, clock, model_fields,
                                 consolidation_thickness, Δt; snow)
    compute_column_thermodynamic_diagnostics!(thermodynamics)

    Φ = thermodynamics.fields
    fill_halo_regions!((Φ.temperature, Φ.liquid_fraction, Φ.brine_salinity, Φ.temperature_energy_derivative,
                        Φ.temperature_salinity_derivative), clock, model_fields)
    return nothing
end

# The column carries its own enthalpy and interface heights, which RK substeps do not reset, so it steps once per full step.
@inline apply_column_thermodynamics_this_stage(timestepper, clock) = true
@inline apply_column_thermodynamics_this_stage(timestepper::SplitRungeKuttaTimeStepper, clock) = clock.stage == timestepper.Nstages
