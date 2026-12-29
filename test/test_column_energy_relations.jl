using ClimaSeaIce.SeaIceThermodynamics:
    BrinePocketConductivity,
    BubblyBrineConductivity,
    FixedDrainedIceSalinityProfile,
    FixedSalinityBrinePocketEnergyRelation,
    QuadraticLiquidusEnergyRelation,
    brine_salinity,
    complete_melt_energy,
    ice_thermal_conductivity,
    internal_energy,
    liquid_fraction,
    salinity_at_normalized_depth,
    salinity_at_normalized_height,
    temperature,
    temperature_energy_derivative,
    temperature_salinity_derivative

using Test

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
end
