"""
    PrescribedBulkSalinity(profile=nothing)

Closure indicating that bulk salinity is prescribed. `profile` is a number, a field, or a function of the normalized
height above the ice base, `ζ ∈ [0, 1]`.
"""
struct PrescribedBulkSalinity{P}
    profile :: P
end

PrescribedBulkSalinity() = PrescribedBulkSalinity(nothing)

"""
    PrognosticBulkSalinity()

Closure indicating that bulk salinity is a prognostic column field.
"""
struct PrognosticBulkSalinity end

@inline convert_parameter(::Type{FT}, value::Number) where FT = convert(FT, value)
@inline convert_parameter(::Type{FT}, value) where FT = value

"""
    BrinePocketConductivity([FT=Oceananigans.defaults.FloatType; fresh_ice_conductivity=2.03, salinity_coefficient=0.13,
                             minimum_conductivity=0.10])

Thermal conductivity of fresh ice lowered by brine pockets (Maykut and Untersteiner, 1971),

```math
k = \\max \\left( k_0 + β \\frac{S}{T}, k_{min} \\right),
```

where ``k_0`` is `fresh_ice_conductivity`, ``β`` is `salinity_coefficient`, ``k_{min}`` is `minimum_conductivity`,
``S`` is the bulk salinity, and ``T`` the temperature in °C. This is the CICE/Icepack BL99 `conduct = "MU71"` closure.
"""
struct BrinePocketConductivity{FT}
    fresh_ice_conductivity :: FT
    salinity_coefficient :: FT
    minimum_conductivity :: FT
end

function BrinePocketConductivity(FT::DataType=Oceananigans.defaults.FloatType; fresh_ice_conductivity = 2.03, salinity_coefficient = 0.13,
                                 minimum_conductivity = 0.10)
    return BrinePocketConductivity{FT}(fresh_ice_conductivity, salinity_coefficient, minimum_conductivity)
end

Base.summary(::BrinePocketConductivity) = "BrinePocketConductivity"

"""
    BubblyBrineConductivity([FT=Oceananigans.defaults.FloatType; kwargs...])

CICE/Icepack BL99 `conduct = "bubbly"` thermal conductivity closure.
"""
struct BubblyBrineConductivity{FT}
    ice_density :: FT
    pure_ice_density :: FT
    minimum_conductivity :: FT
end

function BubblyBrineConductivity(FT::DataType=Oceananigans.defaults.FloatType; ice_density = 917, pure_ice_density = 917,
                                 minimum_conductivity = 0.10)
    return BubblyBrineConductivity{FT}(ice_density, pure_ice_density, minimum_conductivity)
end

Base.summary(::BubblyBrineConductivity) = "BubblyBrineConductivity"

@inline ice_thermal_conductivity(conductivity::Number, T, S) = conductivity

@inline function ice_thermal_conductivity(conductivity::BrinePocketConductivity, T, S)
    T⁻ = min(T, - oftype(T, 1e-11)) # keeps S / T finite as T → 0
    K = conductivity.fresh_ice_conductivity + conductivity.salinity_coefficient * S / T⁻
    return max(K, conductivity.minimum_conductivity)
end

@inline function ice_thermal_conductivity(conductivity::BubblyBrineConductivity, T, S)
    T⁻ = min(T, - oftype(T, 1e-11)) # keeps S / T finite as T → 0
    K = conductivity.ice_density / conductivity.pure_ice_density * (2.11 - 0.011 * T + 0.09 * S / T⁻)
    return max(K, conductivity.minimum_conductivity)
end

# Harmonic (series-resistance) mean of the two adjacent layer conductivities.
@inline function face_thermal_conductivity(conductivity, Tᵇ, Sᵇ, Δzᵇ, Tᵗ, Sᵗ, Δzᵗ)
    Kᵇ = ice_thermal_conductivity(conductivity, Tᵇ, Sᵇ)
    Kᵗ = ice_thermal_conductivity(conductivity, Tᵗ, Sᵗ)
    return (Δzᵇ + Δzᵗ) / (Δzᵇ / Kᵇ + Δzᵗ / Kᵗ)
end

"""
    ConductiveTemperatureTransport([FT=Oceananigans.defaults.FloatType; conductivity=2, diffusivity=0])

Energy transport by conduction down the temperature gradient plus direct diffusion of internal energy.
`conductivity` [W m⁻¹ K⁻¹] is a number or a conductivity closure; `diffusivity` [m² s⁻¹] multiplies the
internal-energy gradient.
"""
struct ConductiveTemperatureTransport{K, D}
    conductivity :: K
    diffusivity :: D
end

function ConductiveTemperatureTransport(FT::DataType=Oceananigans.defaults.FloatType; conductivity = 2, diffusivity = 0)
    return ConductiveTemperatureTransport(convert_parameter(FT, conductivity), convert(FT, diffusivity))
end

"""
    NoSalinityTransport()

Salinity transport closure without diffusion; prognostic bulk salinity only follows the moving grid.
"""
struct NoSalinityTransport end

"""
    BulkSalinityDiffusion([FT=Oceananigans.defaults.FloatType; diffusivity=0])

Closed-boundary diffusion of prognostic bulk salinity.
"""
struct BulkSalinityDiffusion{K}
    diffusivity :: K
end

BulkSalinityDiffusion(FT::DataType=Oceananigans.defaults.FloatType; diffusivity = 0) = BulkSalinityDiffusion(convert(FT, diffusivity))

"""
    NoShortwaveAbsorption()

Shortwave closure with no internal shortwave source.
"""
struct NoShortwaveAbsorption end

"""
    ExponentialShortwaveAbsorption([FT=Oceananigans.defaults.FloatType; surface_transmission=0, attenuation_scale=1])

Beer-law shortwave closure. `surface_transmission` is the magnitude of the downward shortwave flux transmitted
through the top face and `attenuation_scale` the vertical e-folding length. The face shortwave flux is upward-positive,
like every column energy flux, and therefore negative.
"""
struct ExponentialShortwaveAbsorption{T, L}
    surface_transmission :: T
    attenuation_scale :: L
end

function ExponentialShortwaveAbsorption(FT::DataType=Oceananigans.defaults.FloatType; surface_transmission = 0, attenuation_scale = 1)
    return ExponentialShortwaveAbsorption(convert(FT, surface_transmission), convert(FT, attenuation_scale))
end
