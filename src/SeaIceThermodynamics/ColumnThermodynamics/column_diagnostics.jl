#####
##### Diagnostics and column energy step
#####

salinity_diffusivity(::NoSalinityTransport) = 0
salinity_diffusivity(transport::BulkSalinityDiffusion) = transport.diffusivity

@inline shortwave_flux(::NoShortwaveAbsorption, z, zᵗ) = zero(z)
@inline shortwave_flux(absorption::ExponentialShortwaveAbsorption, z, zᵗ) = - absorption.surface_transmission * exp((z - zᵗ) / absorption.attenuation_scale)

@kernel function _compute_column_internal_energy!(Φ, relation)
    i, j, k = @index(Global, NTuple)
    @inbounds Φ.internal_energy[i, j, k] = internal_energy(relation, Φ.temperature[i, j, k], Φ.bulk_salinity[i, j, k])
end

"""
    compute_column_internal_energy!(thermodynamics)

Fill the internal-energy field from the current temperature and bulk-salinity fields.
"""
function compute_column_internal_energy!(thermodynamics::ColumnEnergyThermodynamics)
    grid = thermodynamics.fields.internal_energy.grid
    launch!(architecture(grid), grid, :xyz, _compute_column_internal_energy!, thermodynamics.fields, thermodynamics.relation)
    return nothing
end

@kernel function _compute_column_thermodynamic_diagnostics!(Φ, relation)
    i, j, k = @index(Global, NTuple)

    @inbounds begin
        E = Φ.internal_energy[i, j, k]
        S = Φ.bulk_salinity[i, j, k]

        Φ.temperature[i, j, k] = temperature(relation, E, S)
        Φ.liquid_fraction[i, j, k] = liquid_fraction(relation, E, S)
        Φ.brine_salinity[i, j, k] = brine_salinity(relation, E, S)
        Φ.temperature_energy_derivative[i, j, k] = temperature_energy_derivative(relation, E, S)
        Φ.temperature_salinity_derivative[i, j, k] = temperature_salinity_derivative(relation, E, S)
    end
end

"""
    compute_column_thermodynamic_diagnostics!(thermodynamics)

Fill temperature, liquid fraction, brine salinity, and the thermodynamic derivatives from internal energy and bulk salinity.
"""
function compute_column_thermodynamic_diagnostics!(thermodynamics::ColumnEnergyThermodynamics)
    grid = thermodynamics.fields.internal_energy.grid
    launch!(architecture(grid), grid, :xyz, _compute_column_thermodynamic_diagnostics!, thermodynamics.fields, thermodynamics.relation)
    return nothing
end

# Launched over the Nz + 1 faces; the boundary faces take the adjacent cell values.
@kernel function _compute_column_transport_coefficients!(auxiliary, fields, grid, energy_transport)
    i, j, k = @index(Global, NTuple)
    Nz = size(grid, 3)
    kᵇ = max(k - 1, 1)
    kᵗ = min(k, Nz)
    κT = energy_transport.conductivity

    @inbounds begin
        Tᵇ = fields.temperature[i, j, kᵇ]
        Tᵗ = fields.temperature[i, j, kᵗ]
        Sᵇ = fields.bulk_salinity[i, j, kᵇ]
        Sᵗ = fields.bulk_salinity[i, j, kᵗ]
    end

    Δzᵇ = Δzᶜᶜᶜ(i, j, kᵇ, grid)
    Δzᵗ = Δzᶜᶜᶜ(i, j, kᵗ, grid)

    Kᶜ = ice_thermal_conductivity(κT, Tᵗ, Sᵗ)
    Kᶠ = face_thermal_conductivity(κT, Tᵇ, Sᵇ, Δzᵇ, Tᵗ, Sᵗ, Δzᵗ)
    K  = ifelse(kᵇ == kᵗ, Kᶜ, Kᶠ)

    @inbounds auxiliary.thermal_conductivity[i, j, k] = K
end

"""
    compute_column_transport_coefficients!(thermodynamics)

Compute the face thermal conductivity of the semi-implicit energy solve.
"""
function compute_column_transport_coefficients!(thermodynamics::ColumnEnergyThermodynamics)
    grid = thermodynamics.fields.internal_energy.grid
    launch!(architecture(grid), grid, size(thermodynamics.auxiliary.thermal_conductivity), _compute_column_transport_coefficients!,
            thermodynamics.auxiliary, thermodynamics.fields, grid, thermodynamics.energy_transport)
    return nothing
end

@kernel function _compute_column_shortwave_flux!(I, grid, shortwave_absorption)
    i, j, k = @index(Global, NTuple)
    Nz = size(grid, 3)
    zᵗ = znode(i, j, Nz+1, grid, Center(), Center(), Face())
    @inbounds I[i, j, k] = shortwave_flux(shortwave_absorption, znode(i, j, k, grid, Center(), Center(), Face()), zᵗ)
end

"""
    compute_column_shortwave_flux!(thermodynamics)

Compute the face-centered shortwave flux of the shortwave absorption closure.
"""
function compute_column_shortwave_flux!(thermodynamics::ColumnEnergyThermodynamics)
    grid = thermodynamics.fields.internal_energy.grid
    I = thermodynamics.auxiliary.shortwave_flux
    launch!(architecture(grid), grid, size(I), _compute_column_shortwave_flux!, I, grid, thermodynamics.shortwave_absorption)
    return nothing
end

@inline diffusion_factor(i, j, kᶜ, kᶠ, grid, K::Number, Δt) = Δt * K / (Δzᶜᶜᶜ(i, j, kᶜ, grid) * Δzᶜᶜᶠ(i, j, kᶠ, grid))
@inline diffusion_factor(i, j, kᶜ, kᶠ, grid, K, Δt) = diffusion_factor(i, j, kᶜ, kᶠ, grid, @inbounds(K[i, j, kᶠ]), Δt)

@inline previous_to_current_column_metric_ratio(i, j, k, grid::SeaIceColumnGrid) = previous_column_height(i, j, grid) / column_height(i, j, grid)

# Swept-face displacement: base motion plus the thickness-stretch term (σⁿ - σ⁻) (r - rᵇ).
@inline function column_face_displacement(i, j, k, grid::SeaIceColumnGrid)
    z = sea_ice_discretization(grid)
    δbase = @inbounds z.zᵇⁿ[i, j, 1] - z.zᵇ⁻[i, j, 1]
    σᶜᶜⁿ = σⁿ(i, j, k, grid, Center(), Center(), Face())
    σᶜᶜ⁻ = σ⁻(i, j, k, grid, Center(), Center(), Face())
    return δbase + (σᶜᶜⁿ - σᶜᶜ⁻) * column_reference_height(i, j, k, grid, Face())
end

const ColumnDirichletBoundary = Union{PrescribedTemperature, IceWaterThermalEquilibrium}

@inline column_bottom_reference_temperature(bc, i, j, grid, fields, relation, model_fields) = @inbounds fields.temperature[i, j, 1]
@inline column_bottom_reference_temperature(bc::ColumnDirichletBoundary, i, j, grid, fields, relation, model_fields) =
    bottom_temperature(i, j, grid, bc, relation.phase_transitions, model_fields)

# Congelation at a Dirichlet base lays down ice at the interface temperature (the BL99 new-ice enthalpy); other bases
# sweep in `default`, the start-of-step energy of the bottom cell.
@inline moving_bottom_boundary_value(boundary, i, j, grid, fields, relation, model_fields, default) = default

@inline function moving_bottom_boundary_value(boundary::ColumnDirichletBoundary, i, j, grid, fields, relation, model_fields, default)
    Tᵇ = bottom_temperature(i, j, grid, boundary, relation.phase_transitions, model_fields)
    return internal_energy(relation, Tᵇ, @inbounds(fields.bulk_salinity[i, j, 1]))
end

# Integral of the piecewise-constant old profile over every layer swept by face k, so a face may cross several layers.
# Beyond the old column the sweep takes `cᵇ` below the base and the top-cell value above the surface.
@inline function moving_face_displacement_flux(i, j, k, grid, c, cᵇ)
    Nz = size(grid, 3)
    δz = column_face_displacement(i, j, k, grid)
    σ = σ⁻(i, j, k, grid, Center(), Center(), Face())
    zᶠ = σ * rnode(i, j, k, grid, Center(), Center(), Face())
    zˡ, zᵘ = minmax(zᶠ, zᶠ + δz)
    integral = zero(δz)

    @inbounds begin
        for n in 1:Nz
            zₙ   = σ * rnode(i, j, n, grid, Center(), Center(), Face())
            zₙ₊₁ = σ * rnode(i, j, n+1, grid, Center(), Center(), Face())
            integral += max(min(zᵘ, zₙ₊₁) - max(zˡ, zₙ), zero(δz)) * c[i, j, n]
        end
        zᵇ = σ * rnode(i, j, 1, grid, Center(), Center(), Face())
        zᵗ = σ * rnode(i, j, Nz+1, grid, Center(), Center(), Face())
        integral += max(min(zᵘ, zᵇ) - zˡ, zero(δz)) * cᵇ
        integral += max(zᵘ - max(zˡ, zᵗ), zero(δz)) * c[i, j, Nz]
    end

    return ifelse(δz > 0, integral, -integral)
end

@inline column_boundary_temperature_conductance(i, j, kᶠ, kᶜ, grid, auxiliary) = @inbounds 2 * auxiliary.thermal_conductivity[i, j, kᶠ] / Δzᶜᶜᶜ(i, j, kᶜ, grid)

@inline column_consolidated(height, consolidation_thickness) = (height > 0) & (height ≥ consolidation_thickness)

@inline column_energy_to_complete_melt(relation, E, S, Δz) = (complete_melt_energy(relation, S) - E) * Δz
