using ClimaSeaIce.SeaIceThermodynamics:
    BulkSalinityDiffusion,
    SeaIceVerticalDiscretization,
    ConductiveTemperatureTransport,
    ExponentialShortwaveAbsorption,
    BubblyBrineConductivity,
    FixedDrainedIceSalinityProfile,
    FixedSalinityBrinePocketEnergyRelation,
    FluxBoundary,
    FluxFunction,
    MeltingConstrainedFluxBalance,
    IceWaterThermalEquilibrium,
    BrinePocketConductivity,
    NoSalinityTransport,
    PrescribedTemperature,
    QuadraticLiquidusEnergyRelation,
    brine_salinity,
    column_energy_time_step!,
    column_height,
    column_salinity_time_step!,
    column_surface_stefan_residual_flux,
    column_stefan_thickness_change,
    complete_melt_energy,
    compute_column_shortwave_flux!,
    compute_column_transport_coefficients!,
    evolving_salinity_mushy_thermodynamics,
    ice_thermal_conductivity,
    internal_energy,
    liquid_fraction,
    prescribed_salinity_enthalpy_thermodynamics,
    salinity_at_normalized_depth,
    salinity_at_normalized_height,
    temperature,
    temperature_energy_derivative,
    temperature_salinity_derivative

using ClimaSeaIce: SeaIceModel
using Oceananigans
using Oceananigans.TimeSteppers: Clock, time_step!
using Oceananigans.Fields: interior, set!, ConstantField
using Oceananigans.AbstractOperations: KernelFunctionOperation
using Oceananigans.Operators: Δzᶜᶜᶜ
using Oceananigans: fields, prognostic_fields, prognostic_state, restore_prognostic_state!
using Test

# Unit tests drive the column step with a model-style `external_heat_fluxes = (top, bottom)` set, a clock, no model
# fields, and a zero consolidation thickness so that every column is consolidated.
const TEST_CLOCK = Clock(time = 0.0)
const NO_FIELDS = NamedTuple()
const CONSOLIDATED = ConstantField(0.0)

insulating_fluxes() = (top = 0.0, bottom = 0.0)
insulating_boundaries() = (top = FluxBoundary(), bottom = FluxBoundary())

column_step!(thermodynamics, external_heat_fluxes, Δt) =
    column_energy_time_step!(thermodynamics, external_heat_fluxes, TEST_CLOCK, NO_FIELDS, CONSOLIDATED, Δt)

column_values(field) = vec(Array(interior(field)))
column_integral(c) = sum(interior(Field(c * KernelFunctionOperation{Center, Center, Center}(Δzᶜᶜᶜ, c.grid))))
column_integrated_energy(thermodynamics) = column_integral(thermodynamics.fields.internal_energy)
column_integrated_salinity(thermodynamics) = column_integral(thermodynamics.fields.bulk_salinity)

# Reference conservative remap of piecewise-constant layer averages; uncovered target intervals take `fill_value`.
function conservative_column_remap(source_values, source_faces, target_faces; fill_value = zero(eltype(source_values)))
    target_values = similar(source_values, length(target_faces) - 1)
    for k in eachindex(target_values)
        zᵇ, zᵗ = target_faces[k], target_faces[k+1]
        overlap_integral = zero(eltype(source_values))
        for s in eachindex(source_values)
            overlap = max(min(zᵗ, source_faces[s+1]) - max(zᵇ, source_faces[s]), 0)
            overlap_integral += (source_values[s] - fill_value) * overlap
        end
        target_values[k] = fill_value + overlap_integral / (zᵗ - zᵇ)
    end
    return target_values
end

#####
##### Energy relations
#####

function column_relation_test_states(::Type{FT}) where FT
    temperatures = FT[-40, -20, -5, -1, -0.1]
    salinities = FT[0, 0.5, 4, 8, 15]
    return temperatures, salinities
end

# States below the liquidus: T = T₀ - m S - offset.
function physical_column_relation_test_states(::Type{FT}) where FT
    salinities = FT[0.1, 1, 4, 8, 15]
    offsets = FT[0.05, 0.5, 2, 10, 30]
    return salinities, offsets
end

function test_temperature_inversion(Relation, ::Type{FT}) where FT
    relation = Relation(FT)
    temperatures, salinities = column_relation_test_states(FT)

    maximum_error = zero(FT)
    for T in temperatures, S in salinities
        E = internal_energy(relation, T, S)
        maximum_error = max(maximum_error, abs(temperature(relation, E, S) - T))
    end

    return maximum_error
end

function test_temperature_derivatives(Relation, ::Type{FT}) where FT
    relation = Relation(FT)
    WT = FT === Float32 ? Float64 : FT
    T₀ = relation.phase_transitions.reference_temperature
    m = relation.phase_transitions.liquidus.salinity_slope
    salinities, offsets = physical_column_relation_test_states(FT)

    maximum_error = zero(FT)

    for S in salinities, offset in offsets
        T = T₀ - m * S - offset
        E = internal_energy(relation, T, S)

        dE = sqrt(eps(WT)) * max(abs(WT(E)), one(WT))
        dS = sqrt(eps(WT)) * max(abs(WT(S)), one(WT))

        analytic_energy_derivative = temperature_energy_derivative(relation, E, S)
        finite_difference_energy_derivative = (temperature(relation, WT(E) + dE, WT(S)) -
                                               temperature(relation, WT(E) - dE, WT(S))) / (2 * dE)

        analytic_salinity_derivative = temperature_salinity_derivative(relation, E, S)
        finite_difference_salinity_derivative = (temperature(relation, WT(E), WT(S) + dS) -
                                                 temperature(relation, WT(E), WT(S) - dS)) / (2 * dS)

        energy_derivative_error = abs(analytic_energy_derivative - finite_difference_energy_derivative) /
                                  max(abs(analytic_energy_derivative), abs(finite_difference_energy_derivative), one(FT))

        salinity_derivative_error = abs(analytic_salinity_derivative - finite_difference_salinity_derivative) /
                                    max(abs(analytic_salinity_derivative), abs(finite_difference_salinity_derivative), one(FT))

        maximum_error = max(maximum_error, energy_derivative_error, salinity_derivative_error)
    end

    return maximum_error
end

function test_pure_ice_limit(Relation, ::Type{FT}) where FT
    relation = Relation(FT)
    phase_transitions = relation.phase_transitions
    T₀ = phase_transitions.reference_temperature
    ρc = phase_transitions.density * phase_transitions.heat_capacity
    S = zero(FT)

    maximum_temperature_error = zero(FT)
    maximum_energy_error = zero(FT)
    maximum_derivative_error = zero(FT)

    for T in FT[-40, -20, -5, -1, -0.1, 0]
        E = internal_energy(relation, T, S)
        maximum_temperature_error = max(maximum_temperature_error, abs(temperature(relation, E, S) - T))
        maximum_energy_error = max(maximum_energy_error, abs(E - ρc * (T - T₀)))
        maximum_derivative_error = max(maximum_derivative_error, abs(temperature_energy_derivative(relation, E, S) - inv(ρc)))
    end

    return maximum_temperature_error, maximum_energy_error, maximum_derivative_error
end

function test_liquidus_consistency(Relation, ::Type{FT}) where FT
    relation = Relation(FT)
    liquidus = relation.phase_transitions.liquidus
    T₀ = relation.phase_transitions.reference_temperature
    m = liquidus.salinity_slope
    salinities, offsets = physical_column_relation_test_states(FT)

    maximum_error = zero(FT)
    for S in salinities, offset in offsets
        E = internal_energy(relation, T₀ - m * S - offset, S)
        computed_brine_salinity = brine_salinity(relation, E, S)
        liquidus_temperature = Float64(liquidus.freshwater_melting_temperature) - Float64(m) * Float64(computed_brine_salinity)
        maximum_error = max(maximum_error, abs(Float64(temperature(relation, E, S)) - liquidus_temperature))
    end

    return maximum_error
end

function test_liquid_fraction_bounds(Relation, ::Type{FT}) where FT
    relation = Relation(FT)
    T₀ = relation.phase_transitions.reference_temperature
    m = relation.phase_transitions.liquidus.salinity_slope
    salinities, offsets = physical_column_relation_test_states(FT)

    for S in salinities, offset in offsets
        E = internal_energy(relation, T₀ - m * S - offset, S)
        @test zero(FT) <= liquid_fraction(relation, E, S) <= one(FT)
    end

    return nothing
end

# The complete-melt energy sits on the liquidus, T = T₀ - m S.
function test_complete_melt_temperature(Relation, ::Type{FT}) where FT
    relation = Relation(FT)
    T₀ = relation.phase_transitions.reference_temperature
    m = relation.phase_transitions.liquidus.salinity_slope
    salinities, _ = physical_column_relation_test_states(FT)

    maximum_error = zero(FT)
    for S in salinities
        melt_temperature = temperature(relation, complete_melt_energy(relation, S), S)
        maximum_error = max(maximum_error, abs(melt_temperature - (T₀ - m * S)))
    end

    return maximum_error
end

# BL99 effective heat capacity: ∂E/∂T = ρᵢ (cᵢ + ℒ₀ m S / τ²), with τ = T - T₀.
function test_fixed_salinity_heat_capacity(::Type{FT}) where FT
    relation = FixedSalinityBrinePocketEnergyRelation(FT)
    phase_transitions = relation.phase_transitions
    T₀ = phase_transitions.reference_temperature
    m = phase_transitions.liquidus.salinity_slope
    ρᵢ = phase_transitions.density
    cᵢ = phase_transitions.heat_capacity
    ℒ₀ = phase_transitions.reference_latent_heat
    salinities, offsets = physical_column_relation_test_states(FT)

    maximum_error = zero(FT)
    for S in salinities, offset in offsets
        T = T₀ - m * S - offset
        E = internal_energy(relation, T, S)
        τ = T - T₀
        heat_capacity = inv(temperature_energy_derivative(relation, E, S))
        expected_heat_capacity = ρᵢ * (cᵢ + ℒ₀ * m * S / τ^2)
        relative_error = abs(heat_capacity - expected_heat_capacity) / max(abs(heat_capacity), abs(expected_heat_capacity), one(FT))
        maximum_error = max(maximum_error, relative_error)
    end

    return maximum_error
end

@testset "Column energy relations" begin
    for Relation in (QuadraticLiquidusEnergyRelation, FixedSalinityBrinePocketEnergyRelation)
        @testset "$Relation Float64" begin
            @test test_temperature_inversion(Relation, Float64) < 1e-11
            @test test_temperature_derivatives(Relation, Float64) < 1e-6

            temperature_error, energy_error, derivative_error = test_pure_ice_limit(Relation, Float64)
            @test temperature_error < 1e-12
            @test energy_error < 1e-8
            @test derivative_error < 1e-15

            @test test_liquidus_consistency(Relation, Float64) < 1e-12
            test_liquid_fraction_bounds(Relation, Float64)
            @test test_complete_melt_temperature(Relation, Float64) < 1e-11
        end

        @testset "$Relation Float32" begin
            @test test_temperature_inversion(Relation, Float32) < 1e-5
            @test test_temperature_derivatives(Relation, Float32) < 1e-3

            temperature_error, energy_error, derivative_error = test_pure_ice_limit(Relation, Float32)
            @test temperature_error < 1e-6
            @test energy_error < 1
            @test derivative_error < 1e-7

            @test test_liquidus_consistency(Relation, Float32) < 1e-5
            test_liquid_fraction_bounds(Relation, Float32)
            @test test_complete_melt_temperature(Relation, Float32) < 1e-5
        end
    end

    @testset "Bitz-Lipscomb heat capacity" begin
        @test test_fixed_salinity_heat_capacity(Float64) < 1e-12
        @test test_fixed_salinity_heat_capacity(Float32) < 1e-6
    end
end

function bl99_salinity_reference(depth)
    return setprecision(BigFloat, 256) do
        s = BigFloat(depth)
        Sᵐᵃˣ = BigFloat("3.2")
        a = BigFloat("0.407")
        b = BigFloat("0.573")
        Sᵐᵃˣ / 2 * (1 - cos(big(pi) * s^(a / (s + b))))
    end
end

@testset "Fixed drained-ice salinity profile" begin
    profile = FixedDrainedIceSalinityProfile(Float64)
    depths = [(2k - 1) // 14 for k in 1:7]
    expected = Float64[bl99_salinity_reference(s) for s in depths]
    actual = [salinity_at_normalized_depth(profile, Float64(s)) for s in depths]

    @test maximum(abs.(actual .- expected)) < 1e-14
    @test abs(salinity_at_normalized_depth(profile, 0.0)) < 1e-14
    @test abs(salinity_at_normalized_depth(profile, 1.0) - profile.maximum_salinity) < 1e-14

    heights = range(0, 1, length = 17)
    reversal_errors = [abs(profile(ζ) - salinity_at_normalized_depth(profile, 1 - ζ)) for ζ in heights]
    height_errors = [abs(salinity_at_normalized_height(profile, ζ) - salinity_at_normalized_depth(profile, 1 - ζ)) for ζ in heights]

    @test maximum(reversal_errors) < 1e-14
    @test maximum(height_errors) < 1e-14
end

@testset "CICE-compatible thermal conductivity closures" begin
    maykut = BrinePocketConductivity(Float64)
    bubbly = BubblyBrineConductivity(Float64)

    # k = 2.03 + 0.13 S / T (MU71) and k = 2.11 - 0.011 T + 0.09 S / T (bubbly), in W m⁻¹ K⁻¹
    @test ice_thermal_conductivity(maykut, -20.0, 0.0) ≈ 2.03
    @test ice_thermal_conductivity(maykut, -5.0, 3.2) ≈ 1.9468
    @test ice_thermal_conductivity(bubbly, -20.0, 0.0) ≈ 2.33
    @test ice_thermal_conductivity(bubbly, -5.0, 3.2) ≈ 2.1074

    # near the melting point of salty ice the brine term drives both closures to their minimum
    @test ice_thermal_conductivity(maykut, -1e-12, 5.0) == maykut.minimum_conductivity
    @test ice_thermal_conductivity(bubbly, -1e-12, 5.0) == bubbly.minimum_conductivity

    grid = RectilinearGrid(size = 4, z = SeaIceVerticalDiscretization((0, 1)), topology = (Flat, Flat, Bounded))
    profile = FixedDrainedIceSalinityProfile(Float64)
    thermodynamics = prescribed_salinity_enthalpy_thermodynamics(grid;
        relation = FixedSalinityBrinePocketEnergyRelation(Float64),
        salinity_profile = profile,
        energy_transport = ConductiveTemperatureTransport(conductivity = maykut),
        heat_boundary_conditions = insulating_boundaries())

    set!(thermodynamics; bulk_salinity = profile, T = ζ -> -15 + 10ζ)
    compute_column_transport_coefficients!(thermodynamics)

    T = column_values(thermodynamics.fields.temperature)
    S = column_values(thermodynamics.fields.bulk_salinity)
    K = [ice_thermal_conductivity(maykut, T[k], S[k]) for k in 1:4]
    Kᶠ = column_values(thermodynamics.auxiliary.thermal_conductivity)

    # equal layers in series: harmonic mean at interior faces, the adjacent layer at the boundary faces
    @test Kᶠ[1] ≈ K[1]
    @test Kᶠ[5] ≈ K[4]
    @test Kᶠ[2:4] ≈ [2 * K[k-1] * K[k] / (K[k-1] + K[k]) for k in 2:4]
end

#####
##### Column time stepping
#####

function pure_ice_conductive_column(N; diffusivity = 1.0)
    grid = RectilinearGrid(size = N, z = SeaIceVerticalDiscretization((0, 1)), topology = (Flat, Flat, Bounded))

    relation = QuadraticLiquidusEnergyRelation(Float64)
    heat_capacity = relation.phase_transitions.density * relation.phase_transitions.heat_capacity

    thermodynamics = prescribed_salinity_enthalpy_thermodynamics(grid;
        relation,
        salinity_profile = 0.0,
        energy_transport = ConductiveTemperatureTransport(conductivity = diffusivity * heat_capacity),
        heat_boundary_conditions = insulating_boundaries())

    return thermodynamics, heat_capacity
end

function initialize_cosine_energy_mode!(thermodynamics, heat_capacity; base_energy = -2e7, amplitude = 1e5)
    set!(thermodynamics; bulk_salinity = 0.0, T = ζ -> (base_energy + amplitude * cos(pi * ζ)) / heat_capacity)
    return nothing
end

function spatial_manufactured_solution_error(N; dt = 0.01, diffusivity = 1.0)
    thermodynamics, heat_capacity = pure_ice_conductive_column(N; diffusivity)
    base_energy = -2e7
    amplitude = 1e5

    initialize_cosine_energy_mode!(thermodynamics, heat_capacity; base_energy, amplitude)
    column_step!(thermodynamics, insulating_fluxes(), dt)

    numerical_energy = column_values(thermodynamics.fields.internal_energy)
    exact_amplitude = amplitude / (1 + diffusivity * pi^2 * dt)
    expected_energy = [base_energy + exact_amplitude * cos(pi * (k - 0.5) / N) for k in 1:N]

    return maximum(abs.(numerical_energy .- expected_energy))
end

function temporal_manufactured_solution_error(dt; N = 128, final_time = 0.16, diffusivity = 1.0)
    thermodynamics, heat_capacity = pure_ice_conductive_column(N; diffusivity)
    base_energy = -2e7
    amplitude = 1e5
    steps = round(Int, final_time / dt)

    initialize_cosine_energy_mode!(thermodynamics, heat_capacity; base_energy, amplitude)

    for _ in 1:steps
        column_step!(thermodynamics, insulating_fluxes(), dt)
    end

    numerical_energy = column_values(thermodynamics.fields.internal_energy)
    discrete_eigenvalue = 4 * N^2 * sin(pi / (2N))^2
    exact_amplitude = amplitude * exp(-diffusivity * discrete_eigenvalue * final_time)
    expected_energy = [base_energy + exact_amplitude * cos(pi * (k - 0.5) / N) for k in 1:N]

    return maximum(abs.(numerical_energy .- expected_energy))
end

@testset "Column energy thermodynamics fields and state" begin
    grid = RectilinearGrid(size = 4, z = SeaIceVerticalDiscretization((0, 1)), topology = (Flat, Flat, Bounded))
    relation = QuadraticLiquidusEnergyRelation(Float64)

    fixed = prescribed_salinity_enthalpy_thermodynamics(grid;
        relation,
        salinity_profile = 5.0,
        energy_transport = ConductiveTemperatureTransport(conductivity = 2.0),
        heat_boundary_conditions = insulating_boundaries())

    @test :bulk_salinity ∉ keys(prognostic_fields(fixed))
    @test all(interior(fixed.fields.bulk_salinity) .== 5.0)

    set!(fixed; bulk_salinity = 4.0, T = -5.0)

    E = internal_energy(relation, -5.0, 4.0)

    @test all(interior(fixed.fields.internal_energy) .≈ E)
    @test all(interior(fixed.fields.bulk_salinity) .== 4.0)
    @test all(interior(fixed.fields.temperature) .≈ -5.0)
    @test all(interior(fixed.fields.liquid_fraction) .≈ liquid_fraction(relation, E, 4.0))
    @test all(interior(fixed.fields.brine_salinity) .≈ brine_salinity(relation, E, 4.0))

    evolving = evolving_salinity_mushy_thermodynamics(grid;
        relation,
        energy_transport = ConductiveTemperatureTransport(conductivity = 2.0, diffusivity = 1e-9),
        salinity_transport = BulkSalinityDiffusion(diffusivity = 2e-9),
        heat_boundary_conditions = insulating_boundaries())

    @test :bulk_salinity in keys(prognostic_fields(evolving))

    set!(evolving; E = 3.0, bulk_salinity = 6.0)
    state = deepcopy(prognostic_state(evolving))
    set!(evolving; E = 4.0, bulk_salinity = 7.0)
    restore_prognostic_state!(evolving, state)

    @test all(interior(evolving.fields.internal_energy) .== 3.0)
    @test all(interior(evolving.fields.bulk_salinity) .== 6.0)

    model = SeaIceModel(grid; ice_thermodynamics = evolving, top_heat_flux = 0, bottom_heat_flux = 0)

    @test prognostic_fields(model).E === evolving.fields.internal_energy
    @test prognostic_fields(model).bulk_salinity === evolving.fields.bulk_salinity
    @test fields(model).T === evolving.fields.temperature
end

@testset "Column energy fixed-grid time step" begin
    grid = RectilinearGrid(size = 8, z = SeaIceVerticalDiscretization((0, 1)), topology = (Flat, Flat, Bounded))

    relation = QuadraticLiquidusEnergyRelation(Float64)
    energy_transport = ConductiveTemperatureTransport(conductivity = 2.0)
    dt = 5e3

    thermodynamics = prescribed_salinity_enthalpy_thermodynamics(grid;
        relation,
        salinity_profile = 0.0,
        energy_transport,
        heat_boundary_conditions = insulating_boundaries())

    set!(thermodynamics; bulk_salinity = 0.0, T = ζ -> -12 + 4ζ)

    initial_energy = column_integrated_energy(thermodynamics)
    initial_profile = column_values(thermodynamics.fields.internal_energy)

    column_step!(thermodynamics, insulating_fluxes(), dt)

    @test abs(column_integrated_energy(thermodynamics) - initial_energy) < 1e-7
    @test maximum(abs.(column_values(thermodynamics.fields.internal_energy) .- initial_profile)) > 1e5

    constant = prescribed_salinity_enthalpy_thermodynamics(grid;
        relation,
        salinity_profile = 0.0,
        energy_transport,
        heat_boundary_conditions = insulating_boundaries())

    set!(constant; bulk_salinity = 0.0, T = -10.0)
    constant_energy = column_integrated_energy(constant)
    constant_profile = column_values(constant.fields.internal_energy)

    column_step!(constant, insulating_fluxes(), dt)

    @test maximum(abs.(column_values(constant.fields.internal_energy) .- constant_profile)) < 1e-7
    @test abs(column_integrated_energy(constant) - constant_energy) < 1e-7
    @test maximum(abs.(column_values(constant.fields.temperature) .+ 10)) < 1e-12

    flux_forced = prescribed_salinity_enthalpy_thermodynamics(grid;
        relation,
        salinity_profile = 0.0,
        energy_transport = ConductiveTemperatureTransport(conductivity = 0.0),
        heat_boundary_conditions = insulating_boundaries())

    set!(flux_forced; bulk_salinity = 0.0, T = -10.0)
    flux_forced_energy = column_integrated_energy(flux_forced)
    column_step!(flux_forced, (top = 2.0, bottom = 0.5), 10.0)

    # Upward-positive fluxes: net energy gain is Δt·(Qᵇ − Qᵘ) = 10·(0.5 − 2.0).
    @test abs(column_integrated_energy(flux_forced) - flux_forced_energy - 10.0 * (0.5 - 2.0)) < 1e-8

    shortwave = ExponentialShortwaveAbsorption(surface_transmission = 3.0, attenuation_scale = 0.25)
    shortwave_forced = prescribed_salinity_enthalpy_thermodynamics(grid;
        relation,
        salinity_profile = 0.0,
        energy_transport = ConductiveTemperatureTransport(conductivity = 0.0),
        shortwave_absorption = shortwave,
        heat_boundary_conditions = insulating_boundaries())

    set!(shortwave_forced; bulk_salinity = 0.0, T = -10.0)
    shortwave_forced_energy = column_integrated_energy(shortwave_forced)
    compute_column_shortwave_flux!(shortwave_forced)

    @test column_values(shortwave_forced.auxiliary.shortwave_flux)[end] ≈ -3.0
    @test column_values(shortwave_forced.auxiliary.shortwave_flux)[1] ≈ -3.0 * exp(-4)

    column_step!(shortwave_forced, insulating_fluxes(), 100.0)
    expected_shortwave_change = 100.0 * 3.0 * (1 - exp(-4))

    @test abs(column_integrated_energy(shortwave_forced) - shortwave_forced_energy - expected_shortwave_change) < 1e-8

    base_temperature = -1.8
    top_flux = -3.0
    prescribed_base = prescribed_salinity_enthalpy_thermodynamics(grid;
        relation,
        salinity_profile = 0.0,
        energy_transport,
        heat_boundary_conditions = (top = FluxBoundary(), bottom = PrescribedTemperature(base_temperature)))

    set!(prescribed_base; bulk_salinity = 0.0, T = ζ -> -12 + 4ζ)

    # Reference backward-Euler temperature system for pure ice with a Dirichlet base and a flux top.
    initial_temperature = column_values(prescribed_base.fields.temperature)
    n = length(initial_temperature)
    Δz = 1 / n
    ρc = relation.phase_transitions.density * relation.phase_transitions.heat_capacity
    η = dt / (ρc * Δz)
    conductance = 2 * 2.0 / Δz
    interface_conductance = 2.0 / Δz
    matrix = zeros(n, n)
    rhs = copy(initial_temperature)

    for k in 1:n
        if k == 1     # Dirichlet base
            matrix[k, k] = 1 + η * (conductance + interface_conductance)
            matrix[k, k+1] = -η * interface_conductance
            rhs[k] += η * conductance * base_temperature
        elseif k == n # flux top: the upward-positive top flux enters as -Qᵘ
            matrix[k, k-1] = -η * interface_conductance
            matrix[k, k] = 1 + η * interface_conductance
            rhs[k] -= η * top_flux
        else          # interior
            matrix[k, k-1] = -η * interface_conductance
            matrix[k, k] = 1 + 2 * η * interface_conductance
            matrix[k, k+1] = -η * interface_conductance
        end
    end

    expected_temperature = matrix \ rhs

    column_step!(prescribed_base, (top = top_flux, bottom = 0.0), dt)

    @test maximum(abs.(column_values(prescribed_base.fields.temperature) .- expected_temperature)) < 1e-11
end

# Set the SeaIceVerticalDiscretization interfaces to a previous→current thickness change. `move = :top` keeps the
# base at `surface` and moves the surface (the default, e.g. surface melt/snow-ice); `move = :base` keeps the
# surface at `surface` and moves the base (basal congelation/melt).
function set_column_metric!(grid, previous, current; surface = 0, move = :top)
    z = grid.z
    if move === :top
        fill!(z.zᵇ⁻, surface); fill!(z.zᵇⁿ, surface)
        fill!(z.zᵗ⁻, surface + previous); fill!(z.zᵗⁿ, surface + current)
    else
        fill!(z.zᵗ⁻, surface); fill!(z.zᵗⁿ, surface)
        fill!(z.zᵇ⁻, surface - previous); fill!(z.zᵇⁿ, surface - current)
    end
    return nothing
end

@testset "Column energy moving-grid metric" begin
    grid = RectilinearGrid(size = 4, z = SeaIceVerticalDiscretization((0, 1)), topology = (Flat, Flat, Bounded))

    relation = QuadraticLiquidusEnergyRelation(Float64)
    no_transport = ConductiveTemperatureTransport(conductivity = 0.0)

    thermodynamics = prescribed_salinity_enthalpy_thermodynamics(grid;
        relation,
        salinity_profile = 0.0,
        energy_transport = no_transport,
        heat_boundary_conditions = insulating_boundaries())

    set!(thermodynamics; bulk_salinity = 0.0, T = -10.0)

    initial_energy = column_integrated_energy(thermodynamics)
    initial_profile = column_values(thermodynamics.fields.internal_energy)
    current_metric = 0.75

    set_column_metric!(grid, 1.0, current_metric)
    column_step!(thermodynamics, insulating_fluxes(), 10.0)

    @test column_integrated_energy(thermodynamics) ≈ current_metric * initial_energy
    @test column_values(thermodynamics.fields.internal_energy) ≈ initial_profile

    set_column_metric!(grid, 1.0, 1.0)
    set!(thermodynamics; bulk_salinity = 0.0, T = ζ -> -12 + 8ζ)
    nonuniform_initial_profile = column_values(thermodynamics.fields.internal_energy)
    source_faces = collect(range(0.0, 1.0; length = 5))
    contracted_faces = collect(range(0.0, 0.75; length = 5))
    expected_contracted_profile = conservative_column_remap(nonuniform_initial_profile, source_faces, contracted_faces)

    set_column_metric!(grid, 1.0, 0.75)
    column_step!(thermodynamics, insulating_fluxes(), 10.0)

    @test column_values(thermodynamics.fields.internal_energy) ≈ expected_contracted_profile

    set_column_metric!(grid, 1.0, 1.0)
    set!(thermodynamics; bulk_salinity = 0.0, T = ζ -> -12 + 8ζ)
    nonuniform_initial_profile = column_values(thermodynamics.fields.internal_energy)
    expanded_faces = collect(range(0.0, 1.25; length = 5))
    expected_expanded_profile = conservative_column_remap(nonuniform_initial_profile, source_faces, expanded_faces;
                                                          fill_value = last(nonuniform_initial_profile))

    set_column_metric!(grid, 1.0, 1.25)
    column_step!(thermodynamics, insulating_fluxes(), 10.0)

    @test column_values(thermodynamics.fields.internal_energy) ≈ expected_expanded_profile

    basal_grid = RectilinearGrid(size = 4, z = SeaIceVerticalDiscretization((0, 1)), topology = (Flat, Flat, Bounded))

    # Congelation lays down ice at the basal Dirichlet temperature; the swept enthalpy is the BL99 new-ice
    # enthalpy internal_energy(relation, Tᵇ, S). With zero conductivity the Dirichlet face adds nothing to the
    # interior solve, isolating the conservative basal-fill remap.
    basal_bottom_temperature = -1.8
    fill_energy = internal_energy(relation, basal_bottom_temperature, 0.0)
    basal_growth = prescribed_salinity_enthalpy_thermodynamics(basal_grid;
        relation,
        salinity_profile = 0.0,
        energy_transport = no_transport,
        heat_boundary_conditions = (top = FluxBoundary(), bottom = PrescribedTemperature(basal_bottom_temperature)))

    set_column_metric!(basal_grid, 1.0, 1.0; surface = 1.0, move = :base)
    set!(basal_growth; bulk_salinity = 0.0, T = ζ -> -12 + 8ζ)
    basal_initial_profile = column_values(basal_growth.fields.internal_energy)
    basal_growth_faces = collect(range(-0.25, 1.0; length = 5))
    expected_basal_growth_profile = conservative_column_remap(basal_initial_profile, source_faces, basal_growth_faces;
                                                              fill_value = fill_energy)

    set_column_metric!(basal_grid, 1.0, 1.25; surface = 1.0, move = :base)
    column_step!(basal_growth, insulating_fluxes(), 10.0)

    @test column_values(basal_growth.fields.internal_energy) ≈ expected_basal_growth_profile

    flux_forced = prescribed_salinity_enthalpy_thermodynamics(grid;
        relation,
        salinity_profile = 0.0,
        energy_transport = no_transport,
        heat_boundary_conditions = insulating_boundaries())

    set_column_metric!(grid, 1.0, 1.0)
    set!(flux_forced; bulk_salinity = 0.0, T = -10.0)
    flux_initial_energy = column_integrated_energy(flux_forced)

    set_column_metric!(grid, 1.0, 1.25)
    column_step!(flux_forced, (top = 2.0, bottom = 0.0), 10.0)

    # Upward-positive top flux removes energy: net change is Δt·(−Qᵘ) = −20.
    @test abs(column_integrated_energy(flux_forced) - 1.25 * flux_initial_energy + 20.0) < 1e-8

    salinity_grid = RectilinearGrid(size = 4, z = SeaIceVerticalDiscretization((0, 1)), topology = (Flat, Flat, Bounded))

    evolving = evolving_salinity_mushy_thermodynamics(salinity_grid;
        relation,
        energy_transport = no_transport,
        salinity_transport = NoSalinityTransport(),
        heat_boundary_conditions = insulating_boundaries())

    set!(evolving; bulk_salinity = 5.0, T = -10.0)
    initial_salt = column_integrated_salinity(evolving)
    initial_salinity = column_values(evolving.fields.bulk_salinity)

    set_column_metric!(salinity_grid, 1.0, 1.25)
    column_salinity_time_step!(evolving, 10.0)

    @test column_integrated_salinity(evolving) ≈ 1.25 * initial_salt
    @test column_values(evolving.fields.bulk_salinity) ≈ initial_salinity

    set_column_metric!(salinity_grid, 1.0, 1.0)
    set!(evolving; bulk_salinity = ζ -> 2 + 6ζ, T = -10.0)
    initial_salinity = column_values(evolving.fields.bulk_salinity)
    expected_salinity = conservative_column_remap(initial_salinity, source_faces, contracted_faces)

    set_column_metric!(salinity_grid, 1.0, 0.75)
    column_salinity_time_step!(evolving, 10.0)

    @test column_values(evolving.fields.bulk_salinity) ≈ expected_salinity
end

@testset "Column energy manufactured convergence" begin
    spatial_errors = [spatial_manufactured_solution_error(N) for N in (16, 32, 64)]
    spatial_slopes = log2.(spatial_errors[1:2] ./ spatial_errors[2:3])

    @test all(spatial_errors .< [30, 8, 2])
    @test all(spatial_slopes .> 1.8)

    temporal_errors = [temporal_manufactured_solution_error(dt) for dt in (0.04, 0.02, 0.01)]
    temporal_slopes = log2.(temporal_errors[1:2] ./ temporal_errors[2:3])

    @test all(temporal_errors .< [6000, 3200, 1700])
    @test all(temporal_slopes .> 0.9)
end

function salinity_variance(thermodynamics)
    salinity = column_values(thermodynamics.fields.bulk_salinity)
    mean_salinity = sum(salinity) / length(salinity)
    return sum(abs2, salinity .- mean_salinity) / length(salinity)
end

@testset "Column salinity fixed-grid time step" begin
    grid = RectilinearGrid(size = 8, z = SeaIceVerticalDiscretization((0, 1)), topology = (Flat, Flat, Bounded))

    relation = QuadraticLiquidusEnergyRelation(Float64)
    energy_transport = ConductiveTemperatureTransport(conductivity = 2.0)
    dt = 100

    evolving = evolving_salinity_mushy_thermodynamics(grid;
        relation,
        energy_transport,
        salinity_transport = BulkSalinityDiffusion(diffusivity = 1e-4),
        heat_boundary_conditions = insulating_boundaries())

    set!(evolving; bulk_salinity = ζ -> 5 + sin(2pi * ζ), T = -10.0)

    initial_salt = column_integrated_salinity(evolving)
    initial_salinity = column_values(evolving.fields.bulk_salinity)
    initial_variance = salinity_variance(evolving)

    column_salinity_time_step!(evolving, dt)

    @test abs(column_integrated_salinity(evolving) - initial_salt) < 1e-12
    @test salinity_variance(evolving) <= initial_variance + 1e-13
    @test maximum(abs.(column_values(evolving.fields.bulk_salinity) .- initial_salinity)) > 1e-3

    fixed = prescribed_salinity_enthalpy_thermodynamics(grid;
        relation,
        salinity_profile = 0.0,
        energy_transport,
        heat_boundary_conditions = insulating_boundaries())

    no_transport = evolving_salinity_mushy_thermodynamics(grid;
        relation,
        energy_transport,
        salinity_transport = NoSalinityTransport(),
        heat_boundary_conditions = insulating_boundaries())

    set!(fixed; bulk_salinity = ζ -> 4 + ζ, T = ζ -> -15 + 3ζ)
    set!(no_transport; bulk_salinity = ζ -> 4 + ζ, T = ζ -> -15 + 3ζ)

    initial_no_transport_salinity = column_values(no_transport.fields.bulk_salinity)

    for _ in 1:100
        column_step!(fixed, insulating_fluxes(), 1000)
        column_step!(no_transport, insulating_fluxes(), 1000)
    end

    @test maximum(abs.(column_values(fixed.fields.internal_energy) .- column_values(no_transport.fields.internal_energy))) < 1e-10
    @test maximum(abs.(column_values(fixed.fields.temperature) .- column_values(no_transport.fields.temperature))) < 1e-10
    @test maximum(abs.(column_values(no_transport.fields.bulk_salinity) .- initial_no_transport_salinity)) == 0
    @test maximum(abs.(column_values(fixed.fields.bulk_salinity) .- initial_no_transport_salinity)) == 0
end

@testset "Column melting-limited surface balance" begin
    grid = RectilinearGrid(size = 1, z = SeaIceVerticalDiscretization((0, 1)), topology = (Flat, Flat, Bounded))

    relation = QuadraticLiquidusEnergyRelation(Float64)
    bulk_salinity = 5.0
    initial_temperature = -2.0
    dt = 100.0
    excess_flux = 3.0
    initial_cell_energy = internal_energy(relation, initial_temperature, bulk_salinity)
    melt_cell_energy = complete_melt_energy(relation, bulk_salinity)
    flux_to_melt = (melt_cell_energy - initial_cell_energy) / dt
    requested_flux = flux_to_melt + excess_flux

    # Upward-positive convention: a warming surface flux (heat into the ice) is negative.
    melt_fluxes = (top = -requested_flux, bottom = 0.0)
    thermodynamics = prescribed_salinity_enthalpy_thermodynamics(grid;
        relation,
        salinity_profile = bulk_salinity,
        energy_transport = ConductiveTemperatureTransport(conductivity = 0.0),
        heat_boundary_conditions = (top = MeltingConstrainedFluxBalance(), bottom = FluxBoundary()))

    set!(thermodynamics; bulk_salinity, T = initial_temperature)

    column_step!(thermodynamics, melt_fluxes, dt)

    residual_flux = column_surface_stefan_residual_flux(thermodynamics.heat_boundary_conditions.top, melt_fluxes.top, 1, 1, 1, grid,
                                                        thermodynamics.auxiliary, thermodynamics.fields, relation, TEST_CLOCK, NO_FIELDS, dt)

    @test abs(residual_flux + excess_flux) < 1e-12
    @test abs(first(interior(thermodynamics.fields.internal_energy)) - melt_cell_energy) < 1e-7
    @test abs(column_integrated_energy(thermodynamics) - melt_cell_energy) < 1e-7
end

# Only the flux in excess of the start-of-step complete-melt energy ablates the surface, once per full step.
@testset "Coupled surface melt uses start-of-step enthalpy" begin
    Nz = 4
    h₀ = 0.1
    grid = RectilinearGrid(size = Nz, z = SeaIceVerticalDiscretization((0, 1)), topology = (Flat, Flat, Bounded))

    relation = QuadraticLiquidusEnergyRelation(Float64)
    phase_transitions = relation.phase_transitions
    sea_ice_density = 900.0
    S  = 0.0
    T₀ = -1.0
    Δt = 1000.0
    excess = 500.0

    Δz = h₀ / Nz                                      # uniform metric once the grid is synced to h₀ (Lz = 1)
    E₀ = internal_energy(relation, T₀, S)
    flux_to_melt = (complete_melt_energy(relation, S) - E₀) * Δz / Δt
    requested = flux_to_melt + excess
    expected_volume_change = column_stefan_thickness_change(phase_transitions, sea_ice_density, -excess, Δt)
    full_flux_volume_change = column_stefan_thickness_change(phase_transitions, sea_ice_density, -requested, Δt)

    thermodynamics = prescribed_salinity_enthalpy_thermodynamics(grid;
        relation,
        salinity_profile = S,
        energy_transport = ConductiveTemperatureTransport(conductivity = 0.0),
        heat_boundary_conditions = (top = MeltingConstrainedFluxBalance(), bottom = FluxBoundary()))

    model = SeaIceModel(grid;
        ice_thermodynamics = thermodynamics,
        ice_consolidation_thickness = 0.05,
        sea_ice_density,
        top_heat_flux = -requested,
        bottom_heat_flux = 0)

    set!(model, h = h₀, ℵ = 1)
    set!(thermodynamics; bulk_salinity = S, T = T₀)

    initial_volume = first(interior(model.ice_thickness)) * first(interior(model.ice_concentration))
    time_step!(model, Δt)
    final_volume = first(interior(model.ice_thickness)) * first(interior(model.ice_concentration))
    volume_change = final_volume - initial_volume

    @test isapprox(volume_change, expected_volume_change; rtol = 1e-2)   # only the excess melts
    @test abs(volume_change) < abs(full_flux_volume_change) / 2         # well below melting with the full flux
end

@testset "Column surface melt moves only the surface and reports its mass flux" begin
    grid = RectilinearGrid(size = 4, z = SeaIceVerticalDiscretization((0, 1)), topology = (Flat, Flat, Bounded))
    thermodynamics = prescribed_salinity_enthalpy_thermodynamics(grid;
        salinity_profile = 3.0,
        energy_transport = ConductiveTemperatureTransport(conductivity = 0.0),
        heat_boundary_conditions = (top = MeltingConstrainedFluxBalance(), bottom = FluxBoundary()))

    ρᵢ = 900.0
    Δt = 3600.0
    model = SeaIceModel(grid; ice_thermodynamics = thermodynamics, sea_ice_density = ρᵢ, top_heat_flux = -1000, bottom_heat_flux = 0)
    set!(model, h = 1, ℵ = 1)
    set!(thermodynamics; bulk_salinity = 3.0, T = -0.2)

    for _ in 1:11
        time_step!(model, Δt)
    end

    initial_volume = first(interior(model.ice_thickness)) * first(interior(model.ice_concentration))
    time_step!(model, Δt)
    final_volume = first(interior(model.ice_thickness)) * first(interior(model.ice_concentration))

    @test final_volume < initial_volume
    @test first(interior(model.mass_fluxes.thermodynamics.ice)) ≈ ρᵢ * (final_volume - initial_volume) / Δt
    @test grid.z.zᵇⁿ[1, 1, 1] ≈ -1
    @test column_height(grid, 1, 1) ≈ first(interior(model.ice_thickness))
end

@testset "Column sublimation removes ice at the surface and exchanges no mass with the ocean" begin
    grid = RectilinearGrid(size = 4, z = SeaIceVerticalDiscretization((0, 1)), topology = (Flat, Flat, Bounded))
    thermodynamics = prescribed_salinity_enthalpy_thermodynamics(grid;
        energy_transport = ConductiveTemperatureTransport(conductivity = 0.0),
        heat_boundary_conditions = insulating_boundaries())

    ρᵢ = 900.0
    Jᵛ = 1e-4
    ℵ₀ = 0.8
    Δt = 3600.0
    model = SeaIceModel(grid; ice_thermodynamics = thermodynamics, sea_ice_density = ρᵢ, sublimation = Jᵛ,
                        top_heat_flux = 0, bottom_heat_flux = 0)
    set!(model, h = 1, ℵ = ℵ₀)
    set!(thermodynamics; bulk_salinity = 0.0, T = -5.0)

    time_step!(model, Δt)

    h = first(interior(model.ice_thickness))
    ℵ = first(interior(model.ice_concentration))
    ice_mass_flux = first(interior(model.mass_fluxes.thermodynamics.ice))
    sublimation_mass_flux = first(interior(model.mass_fluxes.sublimation))

    @test h * ℵ ≈ ℵ₀ - Δt * ℵ₀ * Jᵛ / ρᵢ
    @test sublimation_mass_flux ≈ ℵ₀ * Jᵛ
    @test abs(ice_mass_flux + sublimation_mass_flux) < 1e-12
    @test grid.z.zᵇⁿ[1, 1, 1] ≈ -1
    @test column_height(grid, 1, 1) ≈ h
end

@testset "set! syncs the column grid and evaluates profiles at the normalized height" begin
    grid = RectilinearGrid(size = 8, z = SeaIceVerticalDiscretization((0, 2)), topology = (Flat, Flat, Bounded))
    thermodynamics = prescribed_salinity_enthalpy_thermodynamics(grid;
        salinity_profile = 0.0,
        energy_transport = ConductiveTemperatureTransport(conductivity = 2.0),
        heat_boundary_conditions = (top = MeltingConstrainedFluxBalance(), bottom = IceWaterThermalEquilibrium(salinity = 0)))
    model = SeaIceModel(grid; ice_thermodynamics = thermodynamics)

    profile(ζ) = -10 + 5ζ
    set!(thermodynamics; T = profile)
    resting_temperature = column_values(thermodynamics.fields.temperature)

    set!(model, h = 0.3, ℵ = 1)
    set!(thermodynamics; T = profile)

    @test isapprox(column_height(grid, 1, 1), 0.3; rtol = 1e-12)
    @test column_values(thermodynamics.fields.temperature) ≈ resting_temperature
    @test resting_temperature ≈ [profile((k - 1/2) / 8) for k in 1:8]
end

@testset "Column implicit surface temperature solve" begin
    Nz = 8
    grid = RectilinearGrid(size = Nz, z = SeaIceVerticalDiscretization((0, 1)), topology = (Flat, Flat, Bounded))

    relation = QuadraticLiquidusEnergyRelation(Float64)
    conductivity = 2.0
    base_temperature = -8.0
    dt = 1e3

    # Linearized warming atmospheric flux Q(Tₛ) = Q₀ - λ (Tₛ - Tᵣ); a temperature-dependent flux exercises the outer iteration.
    Q₀, λ, Tᵣ = 5.0, 0.5, -10.0
    atmospheric_flux(i, j, grid, T, clock, fields) = Q₀ - λ * (T - Tᵣ)
    top_flux = FluxFunction(atmospheric_flux; top_temperature_dependent = true)
    external_heat_fluxes = (top = top_flux, bottom = 0.0)

    thermodynamics = prescribed_salinity_enthalpy_thermodynamics(grid;
        relation,
        salinity_profile = 0.0,
        energy_transport = ConductiveTemperatureTransport(; conductivity),
        heat_boundary_conditions = (top = MeltingConstrainedFluxBalance(), bottom = PrescribedTemperature(base_temperature)))

    set!(thermodynamics; bulk_salinity = 0.0, T = ζ -> base_temperature + 2ζ)

    for _ in 1:50
        column_step!(thermodynamics, external_heat_fluxes, dt)
    end

    surface_temperature = first(interior(thermodynamics.auxiliary.surface_temperature))
    top_temperature = column_values(thermodynamics.fields.temperature)[end]
    conductance = 2 * conductivity * Nz

    @test surface_temperature <= 1e-12
    # Upward-positive massless-surface balance with top-cell temperature Tᵗ: Q(Tₛ) = conductance·(Tᵗ − Tₛ), to the iteration tolerance.
    @test abs((Q₀ - λ * (surface_temperature - Tᵣ)) - conductance * (top_temperature - surface_temperature)) < 1e-6
end

@testset "A prescribed cold top grows a column without a top_heat_flux" begin
    grid = RectilinearGrid(size = 4, z = SeaIceVerticalDiscretization((0, 1)), topology = (Flat, Flat, Bounded))
    thermodynamics = prescribed_salinity_enthalpy_thermodynamics(grid;
        heat_boundary_conditions = (top = PrescribedTemperature(-10.0), bottom = IceWaterThermalEquilibrium(salinity = 0)))
    model = SeaIceModel(grid; ice_thermodynamics = thermodynamics)

    set!(model, h = 0.5, ℵ = 1)
    set!(thermodynamics; bulk_salinity = 0.0, T = -5.0)
    time_step!(model, 600)

    @test first(interior(model.ice_thickness)) > 0.5
end
