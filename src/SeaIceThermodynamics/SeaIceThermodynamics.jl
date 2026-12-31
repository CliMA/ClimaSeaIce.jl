module SeaIceThermodynamics

export SlabThermodynamics,
       snow_slab_thermodynamics,
       sea_ice_slab_thermodynamics,
       PhaseTransitions,
       QuadraticLiquidusEnergyRelation,
       FixedDrainedIceSalinityProfile,
       salinity_at_normalized_depth,
       salinity_at_normalized_height,
       FixedSalinityBrinePocketEnergyRelation,
       internal_energy,
       temperature,
       temperature_energy_derivative,
       temperature_salinity_derivative,
       liquid_fraction,
       brine_salinity,
       complete_melt_energy,
       BrinePocketConductivity,
       BubblyBrineConductivity,
       ice_thermal_conductivity,
       face_thermal_conductivity,
       ColumnEnergyThermodynamics,
       SeaIceVerticalDiscretization,
       prescribed_salinity_enthalpy_thermodynamics,
       evolving_salinity_mushy_thermodynamics,
       PrescribedBulkSalinity,
       PrognosticBulkSalinity,
       ConductiveTemperatureTransport,
       NoSalinityTransport,
       BulkSalinityDiffusion,
       NoShortwaveAbsorption,
       ExponentialShortwaveAbsorption,
       FluxBoundary,
       MeltingConstrainedFluxBalance,
       IceWaterThermalEquilibrium,
       PrescribedTemperature,
       RadiativeEmission,
       ConductiveFlux,
       IceSnowConductiveFlux,
       UniformThicknessDistribution,
       GammaThicknessDistribution,
       effective_conductivity,
       thermal_resistance,
       FluxFunction,
       LinearizedSurfaceFlux,
       ColumnBasalHeatFlux

using Adapt: Adapt
using Oceananigans: Oceananigans, fields
using Oceananigans.Utils: @apply_regionally, MultiRegionObject, launch!, kernel_time_step

#####
##### A bit of ice_thermodynamics to start the day
#####

struct LinearLiquidus{FT}
    freshwater_melting_temperature :: FT
    salinity_slope :: FT
    depth_slope :: FT
end

"""
    LinearLiquidus(FT = Oceananigans.defaults.FloatType;
                   salinity_slope = 0.0542,            # ᵒC / (g kg⁻¹)
                   depth_slope = 7.89e-4,              # ᵒC / m
                   freshwater_melting_temperature = 0) # ᵒC

Return a liquidus that depends linearly on salinity ``S`` and on the height ``z`` relative to the sea surface,

```math
Tₘ(S, z) = T₀ - m S + λ z ,
```

where ``T₀`` is the `freshwater_melting_temperature`, ``m`` is the `salinity_slope`, and ``λ`` is the `depth_slope`.
With ``m > 0`` and ``λ > 0`` the melting temperature decreases as salinity increases and as depth increases (``z < 0``
below the sea surface). The height ``z`` stands in for the water pressure ``p ≈ - ρ g z`` and is therefore measured
from the sea surface: at the base of floating ice it is set by the weight of the overlying ice and snow
(see `IceWaterThermalEquilibrium`).

`melting_temperature(liquidus, S)` returns the surface value, `melting_temperature(liquidus, S, z)` the value at `z`.

The defaults fit the TEOS-10 freezing point of air-saturated seawater, in Conservative Temperature, within 0.02 K
over `S = 28-36 g kg⁻¹` and the top 1000 m, and assume that salinity is in g kg⁻¹ and temperature is in degrees Celsius.
"""
function LinearLiquidus(FT::DataType=Oceananigans.defaults.FloatType;
                        salinity_slope = 0.0542,            # ᵒC / (g kg⁻¹)
                        depth_slope = 7.89e-4,              # ᵒC / m
                        freshwater_melting_temperature = 0) # ᵒC

    return LinearLiquidus(convert(FT, freshwater_melting_temperature),
                          convert(FT, salinity_slope),
                          convert(FT, depth_slope))
end

@inline function melting_temperature(liquidus::LinearLiquidus, salinity, z = 0)
    return liquidus.freshwater_melting_temperature - liquidus.salinity_slope * salinity + liquidus.depth_slope * z
end

Base.summary(lq::LinearLiquidus) = "LinearLiquidus(freshwater_melting_temperature = $(lq.freshwater_melting_temperature), salinity_slope = $(lq.salinity_slope), depth_slope = $(lq.depth_slope))"

function Base.show(io::IO, lq::LinearLiquidus{FT}) where FT
    print(io, summary(lq), "{", FT, "}", '\n')
    print(io, "├── freshwater_melting_temperature: ", lq.freshwater_melting_temperature, '\n')
    print(io, "├── salinity_slope: ", lq.salinity_slope, '\n')
    print(io, "└── depth_slope: ", lq.depth_slope)
end

struct PhaseTransitions{FT, L}
    density :: FT
    heat_capacity :: FT
    liquid_density :: FT
    liquid_heat_capacity :: FT
    ocean_density :: FT
    reference_latent_heat :: FT
    reference_temperature :: FT
    liquidus :: L
end

"""
    PhaseTransitions(FT=Oceananigans.defaults.FloatType;
                     density               = 917,    # kg m⁻³
                     heat_capacity         = 2000,   # J / (kg ᵒC)
                     liquid_density        = 999.8,  # kg m⁻³
                     liquid_heat_capacity  = 4186,   # J / (kg ᵒC)
                     ocean_density         = 1026,   # kg m⁻³
                     reference_latent_heat = 334e3,  # J kg⁻³
                     reference_temperature = 0,      # ᵒC
                     liquidus = LinearLiquidus(FT))  # default assumes psu, ᵒC

Return a representation of transitions between the solid and liquid phases
of salty water: in other words, the freezing and melting of sea ice.

`PhaseTransitions` stores the thermodynamic parameters shared by the slab sea-ice
and snow parameterizations in `SeaIceModel`, including densities, heat
capacities, a reference latent heat, and the liquidus relation.

The latent heat of fusion ``ℒ(T)`` (more simply just "latent heat") is
a function of temperature ``T`` via

```math
ρ ℒ(T) = ρ ℒ₀ + (ρ_ℓ c_ℓ - ρ c) (T - T₀)
```

where ``ρ`` is the solid `density`, ``ρ_ℓ`` is the liquid density,
``c`` is the solid `heat_capacity`, ``c_ℓ`` is the liquid heat capacity,
and ``T₀`` is a reference temperature, all of which are assumed constant.

The `ocean_density` is the density of the seawater the ice floats in, which sets the
draft of the ice and the snow load at which the ice floods (snow-ice formation).

The default `liquidus` assumes that salinity has practical salinity units (psu)
and that temperature is degrees Celsius.
"""
@inline function PhaseTransitions(FT=Oceananigans.defaults.FloatType;
                                  density               = 917,    # kg m⁻³
                                  heat_capacity         = 2000,   # J / (kg ᵒC)
                                  liquid_density        = 999.8,  # kg m⁻³
                                  liquid_heat_capacity  = 4186,   # J / (kg ᵒC)
                                  ocean_density         = 1026,   # kg m⁻³
                                  reference_latent_heat = 334e3,  # J kg⁻³
                                  reference_temperature = 0,      # ᵒC
                                  liquidus = LinearLiquidus(FT))

    return PhaseTransitions(convert(FT, density),
                            convert(FT, heat_capacity),
                            convert(FT, liquid_density),
                            convert(FT, liquid_heat_capacity),
                            convert(FT, ocean_density),
                            convert(FT, reference_latent_heat),
                            convert(FT, reference_temperature),
                            liquidus)
end

function Base.show(io::IO, pt::PhaseTransitions{FT}) where FT
    print(io, "PhaseTransitions{", FT, "}", '\n')
    print(io, "├── density: ", pt.density, '\n')
    print(io, "├── heat_capacity: ", pt.heat_capacity, '\n')
    print(io, "├── liquid_density: ", pt.liquid_density, '\n')
    print(io, "├── liquid_heat_capacity: ", pt.liquid_heat_capacity, '\n')
    print(io, "├── ocean_density: ", pt.ocean_density, '\n')
    print(io, "├── reference_latent_heat: ", pt.reference_latent_heat, '\n')
    print(io, "├── reference_temperature: ", pt.reference_temperature, '\n')
    print(io, "└── liquidus: ", summary(pt.liquidus))
end

"""
    latent_heat(phase_transitions::PhaseTransitions, T)

Return the per-mass latent heat of fusion of pure ice at temperature `T`,

```math
ℒ(T) = ℒ₀ + \\left(\\frac{ρ_ℓ c_ℓ}{ρ} - c\\right)(T - T₀) ,
```

where ``ρ``, ``c`` are the microscopic pure-ice density and heat capacity,
``ρ_ℓ``, ``c_ℓ`` are the liquid density and heat capacity, and ``T₀`` is the
reference temperature at which the reference latent heat ``ℒ₀`` is defined.

This is the per-mass form of the volumetric expression
``ρ ℒ(T) = ρ ℒ₀ + (ρ_ℓ c_ℓ - ρ c)(T - T₀)`` (divided through by ``ρ``).

The returned quantity is per unit mass of pure ice. To obtain energy per
unit volume of a porous medium (snow or sea ice), multiply by the bulk
density of that medium.
"""
@inline function latent_heat(phase_transitions::PhaseTransitions, T)
    T₀ = phase_transitions.reference_temperature
    ℒ₀ = phase_transitions.reference_latent_heat
    ρ  = phase_transitions.density
    ρℓ = phase_transitions.liquid_density
    c  = phase_transitions.heat_capacity
    cℓ = phase_transitions.liquid_heat_capacity

    return ℒ₀ + (ρℓ * cℓ / ρ - c) * (T - T₀)
end

# Fallback for no ice_thermodynamics
@inline thermodynamic_tendency(i, j, k, grid, ::Nothing, args...) = zero(grid)

include("HeatBoundaryConditions/HeatBoundaryConditions.jl")

using Oceananigans.Fields: field, Field, Center, Face, ConstantField

using .HeatBoundaryConditions: IceWaterThermalEquilibrium, MeltingConstrainedFluxBalance,
                               RadiativeEmission, FluxFunction, LinearizedSurfaceFlux, PrescribedTemperature,
                               FluxBoundary, bottom_temperature, getflux, get_tracer

# Enthalpy thermodynamics is not included in this module yet.
# include("EnthalpyMethodThermodynamics.jl")

include("slab_heat_and_tracer_fluxes.jl")
include("ColumnThermodynamics/ColumnThermodynamics.jl")
include("slab_sea_ice_thermodynamics.jl")
include("slab_thermodynamics_tendencies.jl")
include("thermodynamic_time_step.jl")

end
