@kernel function _cache_column_bottom_external_flux!(Qᵇ, fields, grid, Qe, clock, model_fields)
    i, j = @index(Global, NTuple)
    @inbounds Qᵇ[i, j, 1] = getflux(Qe, i, j, grid, fields.temperature[i, j, 1], clock, model_fields)
end

"""
    cache_column_bottom_external_flux!(thermodynamics, bottom_external_heat_flux, clock, model_fields)

Evaluate the bottom external heat flux once per step, at the bottom-cell temperature.
"""
function cache_column_bottom_external_flux!(th::ColumnEnergyThermodynamics, bottom_external_heat_flux, clock, model_fields)
    grid = th.fields.internal_energy.grid
    launch!(architecture(grid), grid, :xy, _cache_column_bottom_external_flux!, th.auxiliary.bottom_external_flux,
            th.fields, grid, bottom_external_heat_flux, clock, model_fields)
    return nothing
end

function column_surface_energy_solve!(top_boundary, th::ColumnEnergyThermodynamics, external_heat_fluxes, clock, model_fields,
                                      consolidation_thickness, Δt)
    assemble_column_energy_system!(th, external_heat_fluxes, clock, model_fields, consolidation_thickness, Δt)
    solve!(th.fields.internal_energy, th.solver, th.auxiliary.rhs)
    return nothing
end

# Every outer iteration restarts from the start-of-step enthalpy.
function column_surface_energy_solve!(::MeltingConstrainedFluxBalance, thermodynamics::ColumnEnergyThermodynamics,
                                      external_heat_fluxes, clock, model_fields, consolidation_thickness, Δt; max_iterations = 20)
    grid = thermodynamics.fields.internal_energy.grid
    tolerance = sqrt(eps(eltype(grid)))
    Tₛ = interior(thermodynamics.auxiliary.surface_temperature)
    E = interior(thermodynamics.fields.internal_energy)
    Nz = size(grid, 3)

    E⁰ = copy(E)
    interior(thermodynamics.auxiliary.surface_start_energy) .= view(E⁰, :, :, Nz:Nz)
    Tₛ⁻ = similar(Tₛ)

    for iteration in 1:max_iterations
        Tₛ⁻ .= Tₛ
        E .= E⁰
        compute_column_thermodynamic_diagnostics!(thermodynamics)
        assemble_column_energy_system!(thermodynamics, external_heat_fluxes, clock, model_fields, consolidation_thickness, Δt)
        solve!(thermodynamics.fields.internal_energy, thermodynamics.solver, thermodynamics.auxiliary.rhs)
        compute_column_thermodynamic_diagnostics!(thermodynamics)
        update_column_surface_temperature!(thermodynamics, external_heat_fluxes.top, clock, model_fields)
        maximum(abs, Tₛ .- Tₛ⁻) <= tolerance && break
    end

    return nothing
end

function column_energy_time_step!(thermodynamics::ColumnEnergyThermodynamics, external_heat_fluxes, clock, model_fields, consolidation_thickness, Δt)
    compute_column_thermodynamic_diagnostics!(thermodynamics)
    compute_column_transport_coefficients!(thermodynamics)
    compute_column_shortwave_flux!(thermodynamics)
    column_surface_energy_solve!(thermodynamics.heat_boundary_conditions.top, thermodynamics, external_heat_fluxes, clock, model_fields,
                                 consolidation_thickness, Δt)
    compute_column_thermodynamic_diagnostics!(thermodynamics)
    column_salinity_time_step!(thermodynamics, Δt)
    return nothing
end

@inline apply_column_thermodynamics_this_stage(timestepper, clock) = true
@inline apply_column_thermodynamics_this_stage(timestepper::SplitRungeKuttaTimeStepper, clock) = clock.stage == timestepper.Nstages

function thermodynamic_time_step!(model, th::ColumnEnergyThermodynamics, ::Nothing, Δt)
    apply_column_thermodynamics_this_stage(model.timestepper, model.clock) || return nothing
    model_fields = fields(model)
    cache_column_bottom_external_flux!(th, model.external_heat_fluxes.bottom, model.clock, model_fields)
    external_heat_fluxes = (top = model.external_heat_fluxes.top, bottom = th.auxiliary.bottom_external_flux)
    column_energy_time_step!(th, external_heat_fluxes, model.clock, model_fields, model.ice_consolidation_thickness, Δt)
    column_stefan_volume_update!(th, model, external_heat_fluxes, Δt)
    return nothing
end
