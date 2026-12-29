"""
    AbstractColumnEnergyRelation

Supertype for the relations between volumetric internal energy, temperature, and bulk salinity of a sea-ice
mixture with a linear liquidus and zero solid-ice salinity.
"""
abstract type AbstractColumnEnergyRelation end

@inline liquidus_slope(relation::AbstractColumnEnergyRelation) = relation.phase_transitions.liquidus.salinity_slope
@inline reference_temperature(relation::AbstractColumnEnergyRelation) = relation.phase_transitions.reference_temperature

@inline solid_volumetric_heat_capacity(relation::AbstractColumnEnergyRelation) = relation.phase_transitions.density * relation.phase_transitions.heat_capacity

"""
    internal_energy(relation::AbstractColumnEnergyRelation, temperature, bulk_salinity)

Return the volumetric internal energy of a mushy sea-ice mixture with temperature `temperature`
and bulk salinity `bulk_salinity`, assuming vanishing solid-ice salinity. The relation depends on the liquidus of
`relation.phase_transitions` through `internal_energy(liquidus, relation, temperature, bulk_salinity)`.
"""
@inline internal_energy(relation::AbstractColumnEnergyRelation, temperature, bulk_salinity) =
    internal_energy(relation.phase_transitions.liquidus, relation, temperature, bulk_salinity)

@inline function internal_energy(::LinearLiquidus, relation, temperature, bulk_salinity)
    T₀ = reference_temperature(relation)
    m  = liquidus_slope(relation)
    a  = solid_volumetric_heat_capacity(relation)
    b  = liquid_volumetric_heat_capacity(relation) - a
    c  = reference_volumetric_latent_heat(relation)
    ΔT = temperature - T₀
    mS = m * bulk_salinity
    return ifelse(mS == 0, a * ΔT, a * ΔT - b * mS - c * mS / ΔT)
end

"""
    temperature(relation::AbstractColumnEnergyRelation, internal_energy, bulk_salinity)

Recover temperature from volumetric `internal_energy` and bulk salinity by inverting the liquidus-energy relation
through `temperature(liquidus, relation, internal_energy, bulk_salinity)`. With a `LinearLiquidus` the relation is
quadratic in temperature and the inverse is its cold/mushy root; a nonlinear liquidus needs a root solve.
"""
@inline temperature(relation::AbstractColumnEnergyRelation, internal_energy, bulk_salinity) =
    temperature(relation.phase_transitions.liquidus, relation, internal_energy, bulk_salinity)

@inline function temperature(::LinearLiquidus, relation, internal_energy, bulk_salinity)
    T₀ = reference_temperature(relation)
    m  = liquidus_slope(relation)
    a  = solid_volumetric_heat_capacity(relation)
    b  = liquid_volumetric_heat_capacity(relation) - a
    c  = reference_volumetric_latent_heat(relation)

    mS = m * bulk_salinity

    # a ΔT² - B ΔT - c mS = 0, with discriminant Δ
    B = internal_energy + b * mS
    Δ = B^2 + 4 * a * c * mS

    ΔT₁ = -2 * c * mS / (sqrt(Δ) + B)
    ΔT₂ = (B - sqrt(Δ)) / (2 * a)
    ΔT  = ifelse(B > 0, ΔT₁, ΔT₂)

    return ifelse(mS == 0, T₀ + internal_energy / a, T₀ + ΔT)
end

@inline function temperature_denominator(relation::AbstractColumnEnergyRelation, internal_energy, bulk_salinity)
    T₀ = reference_temperature(relation)
    m  = liquidus_slope(relation)
    a  = solid_volumetric_heat_capacity(relation)
    c  = reference_volumetric_latent_heat(relation)
    mS = m * bulk_salinity
    ΔT = temperature(relation, internal_energy, bulk_salinity) - T₀
    return ifelse(mS == 0, a, a + c * mS / ΔT^2)
end

"""
    temperature_energy_derivative(relation, internal_energy, bulk_salinity)

Return `dT / dE` at fixed bulk salinity.
"""
@inline temperature_energy_derivative(relation::AbstractColumnEnergyRelation, internal_energy, bulk_salinity) = inv(temperature_denominator(relation, internal_energy, bulk_salinity))

"""
    temperature_salinity_derivative(relation, internal_energy, bulk_salinity)

Return `dT / dS` at fixed internal energy.
"""
@inline function temperature_salinity_derivative(relation::AbstractColumnEnergyRelation, internal_energy, bulk_salinity)
    T₀ = reference_temperature(relation)
    m  = liquidus_slope(relation)
    a  = solid_volumetric_heat_capacity(relation)
    b  = liquid_volumetric_heat_capacity(relation) - a
    c  = reference_volumetric_latent_heat(relation)
    ΔT = temperature(relation, internal_energy, bulk_salinity) - T₀
    denominator = a + c * m * bulk_salinity / ΔT^2
    return m * (b + c / ΔT) / denominator
end

"""
    liquid_fraction(relation, internal_energy, bulk_salinity)

Return the liquid fraction implied by the zero-solid-salinity closure.
"""
@inline function liquid_fraction(relation::AbstractColumnEnergyRelation, internal_energy, bulk_salinity)
    T₀ = reference_temperature(relation)
    m  = liquidus_slope(relation)
    T  = temperature(relation, internal_energy, bulk_salinity)
    return ifelse(bulk_salinity == 0, zero(T), m * bulk_salinity / (T₀ - T))
end

"""
    brine_salinity(relation, internal_energy, bulk_salinity)

Return the brine salinity implied by the linear liquidus.
"""
@inline function brine_salinity(relation::AbstractColumnEnergyRelation, internal_energy, bulk_salinity)
    T₀ = reference_temperature(relation)
    m  = liquidus_slope(relation)
    T  = temperature(relation, internal_energy, bulk_salinity)
    return (T₀ - T) / m
end

"""
    complete_melt_energy(relation, bulk_salinity)

Return the volumetric energy threshold above which sea ice with bulk salinity `bulk_salinity` is completely liquid.
"""
@inline function complete_melt_energy(relation::AbstractColumnEnergyRelation, bulk_salinity)
    m = liquidus_slope(relation)
    return reference_volumetric_latent_heat(relation) - liquid_volumetric_heat_capacity(relation) * m * bulk_salinity
end

"""
    QuadraticLiquidusEnergyRelation([FT=Oceananigans.defaults.FloatType; phase_transitions])

Thermodynamic relation for a zero-solid-salinity sea-ice mixture with a linear liquidus.
The relation maps between temperature, bulk salinity, and volumetric internal energy and
provides derivatives for semi-implicit column solves. Uses the liquid density for the liquid
volumetric properties.
"""
struct QuadraticLiquidusEnergyRelation{PT} <: AbstractColumnEnergyRelation
    phase_transitions :: PT
end

function QuadraticLiquidusEnergyRelation(FT::DataType=Oceananigans.defaults.FloatType; phase_transitions = PhaseTransitions(FT))
    return QuadraticLiquidusEnergyRelation(phase_transitions)
end

Base.summary(::QuadraticLiquidusEnergyRelation) = "QuadraticLiquidusEnergyRelation"

function Base.show(io::IO, relation::QuadraticLiquidusEnergyRelation)
    print(io, "QuadraticLiquidusEnergyRelation", '\n')
    print(io, "`-- phase_transitions: ", summary(relation.phase_transitions))
end

@inline liquid_volumetric_heat_capacity(relation::QuadraticLiquidusEnergyRelation) = relation.phase_transitions.liquid_density * relation.phase_transitions.liquid_heat_capacity

@inline reference_volumetric_latent_heat(relation::QuadraticLiquidusEnergyRelation) = relation.phase_transitions.liquid_density * relation.phase_transitions.reference_latent_heat

"""
    FixedDrainedIceSalinityProfile([FT=Oceananigans.defaults.FloatType; maximum_salinity=3.2,
                                    shape_parameter_a=0.407, shape_parameter_b=0.573])

CICE/Icepack BL99 fixed drained-ice salinity profile, a function of the normalized height above the ice base
`ζ ∈ [0, 1]`. With the normalized depth below the surface ``s = 1 - ζ``, the bulk salinity is

```math
S(s) = \\frac{S_{max}}{2} \\left[ 1 - \\cos \\left( π s^{a / (s + b)} \\right) \\right],
```

where ``S_{max}`` is `maximum_salinity` and ``a`` and ``b`` are `shape_parameter_a` and `shape_parameter_b`.
Salinity increases from zero at the surface to ``S_{max}`` at the base, and the depth-dependent exponent ``a / (s + b)``
sets how fast. The defaults are Icepack's `saltmax`, `nsal`, and `msal` (Bitz and Lipscomb, 1999).
"""
struct FixedDrainedIceSalinityProfile{FT} <: Function
    maximum_salinity :: FT
    shape_parameter_a :: FT
    shape_parameter_b :: FT
end

function FixedDrainedIceSalinityProfile(FT::DataType=Oceananigans.defaults.FloatType; maximum_salinity = 3.2, shape_parameter_a = 0.407, shape_parameter_b = 0.573)
    return FixedDrainedIceSalinityProfile{FT}(maximum_salinity, shape_parameter_a, shape_parameter_b)
end

Base.summary(::FixedDrainedIceSalinityProfile) = "FixedDrainedIceSalinityProfile"

function Base.show(io::IO, profile::FixedDrainedIceSalinityProfile{FT}) where FT
    print(io, "FixedDrainedIceSalinityProfile{", FT, "}", '\n')
    print(io, "|-- maximum_salinity: ", profile.maximum_salinity, '\n')
    print(io, "|-- shape_parameter_a: ", profile.shape_parameter_a, '\n')
    print(io, "`-- shape_parameter_b: ", profile.shape_parameter_b)
end

@inline function salinity_at_normalized_depth(profile::FixedDrainedIceSalinityProfile, s)
    exponent = profile.shape_parameter_a / (s + profile.shape_parameter_b)
    return profile.maximum_salinity / 2 * (one(s) - cos(oftype(s, π) * s^exponent))
end

@inline salinity_at_normalized_height(profile::FixedDrainedIceSalinityProfile, ζ) = salinity_at_normalized_depth(profile, one(ζ) - ζ)
@inline (profile::FixedDrainedIceSalinityProfile)(ζ) = salinity_at_normalized_height(profile, ζ)

"""
    FixedSalinityBrinePocketEnergyRelation([FT=Oceananigans.defaults.FloatType; phase_transitions])

Fixed-salinity drained-ice thermodynamic relation for reproducing CICE/Icepack BL99 column physics. 
The shifted internal energy is `E = ρᵢ cᵢ T - ρᵢ (c_w - cᵢ) m S - ρᵢ ℒ₀ m S / T`.
"""
struct FixedSalinityBrinePocketEnergyRelation{PT} <: AbstractColumnEnergyRelation
    phase_transitions :: PT
end

function FixedSalinityBrinePocketEnergyRelation(FT::DataType=Oceananigans.defaults.FloatType;
                                                phase_transitions = PhaseTransitions(FT; heat_capacity = 2106, liquid_heat_capacity = 4218))
    return FixedSalinityBrinePocketEnergyRelation(phase_transitions)
end

Base.summary(::FixedSalinityBrinePocketEnergyRelation) = "FixedSalinityBrinePocketEnergyRelation"

function Base.show(io::IO, relation::FixedSalinityBrinePocketEnergyRelation)
    print(io, "FixedSalinityBrinePocketEnergyRelation", '\n')
    print(io, "`-- phase_transitions: ", summary(relation.phase_transitions))
end

# BL99 scales the liquid volumetric properties by the ice density rather than the liquid density.
@inline liquid_volumetric_heat_capacity(relation::FixedSalinityBrinePocketEnergyRelation) = relation.phase_transitions.density * relation.phase_transitions.liquid_heat_capacity

@inline reference_volumetric_latent_heat(relation::FixedSalinityBrinePocketEnergyRelation) = relation.phase_transitions.density * relation.phase_transitions.reference_latent_heat
