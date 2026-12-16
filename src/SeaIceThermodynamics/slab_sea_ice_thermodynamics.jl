using Oceananigans: prognostic_state, restore_prognostic_state!
using Oceananigans.Fields: set!

"""
    ProportionalEvolution()

Parameterize sea-ice concentration changes by partitioning thermodynamic volume
change between lateral and vertical growth using the proportional-evolution rule
introduced by [Hibler 1979](@cite Hibler1979).

References
==========

- Hibler, W. D. III (1979). A Dynamic Thermodynamic Sea Ice Model. Journal of Physical Oceanography, 9(4), 815-846. doi:10.1175/1520-0485(1979)009<0815:ADTSIM>2.0.CO;2.
"""
struct ProportionalEvolution end

"""
    OpenWaterProportionalEvolution(grid)

Like [`ProportionalEvolution`](@ref), but the concentration grows only with the ice that forms in open water,
as in [Hibler 1979](@cite Hibler1979):

```math
∂_t ℵ = \\frac{\\min(∂_t 𝓋, 𝒢ᵒʷ)}{hᶜ}, \\qquad 𝒢ᵒʷ = \\frac{\\max(0, -𝒬ᵒʷ)}{ρᵢ ℒ},
```

where ``𝒬ᵒʷ`` is the per-cell heat flux lost by the open water to new ice (negative when ice forms),
written into the `open_water_heat_flux` field by a coupled ocean. Growth under existing ice
thickens it without increasing the concentration. A cell without ice grows as with `ProportionalEvolution`.
"""
struct OpenWaterProportionalEvolution{Q}
    open_water_heat_flux :: Q
end

OpenWaterProportionalEvolution(grid::AbstractGrid) = OpenWaterProportionalEvolution(Field{Center, Center, Nothing}(grid))

Adapt.adapt_structure(to, e::OpenWaterProportionalEvolution) =
    OpenWaterProportionalEvolution(Adapt.adapt(to, e.open_water_heat_flux))

struct SlabThermodynamics{ST, HBC, CF, CE}
    top_surface_temperature   :: ST
    heat_boundary_conditions  :: HBC
    internal_heat_flux        :: CF
    concentration_evolution   :: CE
end

Adapt.adapt_structure(to, t::SlabThermodynamics) =
    SlabThermodynamics(Adapt.adapt(to, t.top_surface_temperature),
                       Adapt.adapt(to, t.heat_boundary_conditions),
                       Adapt.adapt(to, t.internal_heat_flux),
                       Adapt.adapt(to, t.concentration_evolution))

const SSIT = SlabThermodynamics

"""
    snow_slab_thermodynamics(grid;
                             conductivity = 0.31,
                             itd_shape = nothing,
                             kw...)

Construct a `SlabThermodynamics` with default parameters appropriate for snow:
conductivity = 0.31 W/(m K), conducting through the sub-grid thickness distribution `itd_shape` of the snow.
Bulk density and all phase-transition parameters live on `SeaIceModel` (as `snow_density` and `phase_transitions`
respectively).
"""
function snow_slab_thermodynamics(grid;
                                  conductivity = 0.31, # W/(m K)
                                  itd_shape = nothing,
                                  kw...)

    FT = eltype(grid)
    internal_heat_flux = ConductiveFlux(FT; conductivity, itd_shape)
    return SlabThermodynamics(grid; internal_heat_flux, kw...)
end

Base.summary(therm::SSIT) = "SlabThermodynamics"

function Base.show(io::IO, therm::SSIT)
    print(io, "SlabThermodynamics", '\n')
    print(io, "└── top_surface_temperature: ", summary(therm.top_surface_temperature))
end

Oceananigans.fields(therm::SSIT) = (; Tu = therm.top_surface_temperature)
Oceananigans.prognostic_fields(therm::SSIT) = NamedTuple()

"""
    SlabThermodynamics(grid; kw...)

A minimal slab representation of a single sea-ice or snow layer.

The object stores:

- the prognostic top surface temperature,
- top and bottom heat boundary conditions,
- an internal heat-flux model (for example `ConductiveFlux`), and
- the concentration-evolution rule used when thermodynamic growth or melt
  changes ice volume.

Shared thermodynamic material properties such as densities, latent heat, and
the liquidus relation are stored at the `SeaIceModel` level and threaded into
the tendency kernels via `model.phase_transitions`.
"""
function SlabThermodynamics(grid;
                            top_surface_temperature        = nothing,
                            top_heat_boundary_condition    = MeltingConstrainedFluxBalance(),
                            bottom_heat_boundary_condition = IceWaterThermalEquilibrium(),
                            # Default internal flux: thermal conductivity of 2 kg m s⁻³ K⁻¹, appropriate for freshwater ice
                            internal_heat_flux             = ConductiveFlux(eltype(grid), conductivity=2),
                            concentration_evolution        = ProportionalEvolution())

    if isnothing(top_surface_temperature)
        if top_heat_boundary_condition isa PrescribedTemperature
            top_surface_temperature = top_heat_boundary_condition.temperature
            top_surface_temperature = field((Center, Center, Nothing), top_surface_temperature, grid)
        else
            top_surface_temperature = Field{Center, Center, Nothing}(grid)
        end
    end

    heat_boundary_conditions = (top = top_heat_boundary_condition,
                                bottom = bottom_heat_boundary_condition)

    return SlabThermodynamics(top_surface_temperature,
                              heat_boundary_conditions,
                              internal_heat_flux,
                              concentration_evolution)
end

"""
    sea_ice_slab_thermodynamics(grid; kw...)

Construct a `SlabThermodynamics` with default parameters appropriate for sea ice:
conductivity = 2 W/(m K). Bulk density and all phase-transition parameters live
on `SeaIceModel` (as `sea_ice_density` and `phase_transitions` respectively).
"""
sea_ice_slab_thermodynamics(grid; kw...) = SlabThermodynamics(grid; kw...)

writable_top_surface_temperature(therm, grid) = therm

function writable_top_surface_temperature(therm::SSIT{<:ConstantField}, grid)
    Tu = Field{Center, Center, Nothing}(grid)
    set!(Tu, therm.top_surface_temperature[1, 1, 1])
    return SlabThermodynamics(Tu,
                              therm.heat_boundary_conditions,
                              therm.internal_heat_flux,
                              therm.concentration_evolution)
end

#####
##### Flux-function assembly (used by tendency kernels)
#####

"""
    internal_flux_function(flux, phase_transitions, bottom_heat_boundary_condition)

Wrap a raw internal-flux coefficient (`ConductiveFlux`, `IceSnowConductiveFlux`,
user `Function`, or user struct) in the `FluxFunction` shape expected by the
surface-temperature solver and by `getflux`. The wrapper is built at the
tendency-kernel level so that `phase_transitions` and `bottom_heat_boundary_condition`
can be read from `model.phase_transitions` and the slab's heat BCs without
threading those values through `SlabThermodynamics` at construction time.

If `flux` is already a `FluxFunction`, it is returned unchanged — the user
is assumed to have fully assembled the wrapper themselves, and the kernel
does not inject its own parameters.

To plug a custom flux-coefficient struct into the bare-ice slab, extend the
`flux_kernel` dispatch:

```julia
struct MyInternalFlux{T}
    some_parameter :: T
end

# Signature must match the standard FluxFunction kernel:
#   (i, j, grid, Tu, clock, fields, parameters) -> Q
@inline function my_internal_flux(i, j, grid, Tu, clock, fields, parameters)
    flux = parameters.flux         # ::MyInternalFlux
    # ...use `flux.some_parameter`, `fields.h`, etc...
end

ClimaSeaIce.SeaIceThermodynamics.flux_kernel(::MyInternalFlux) = my_internal_flux
```

Once `flux_kernel` dispatches, `MyInternalFlux` can be passed to any
`SlabThermodynamics`/`sea_ice_slab_thermodynamics`/`snow_slab_thermodynamics`
constructor as `internal_heat_flux = MyInternalFlux(...)`.

The layered snow+ice path additionally assumes that each layer's flux
coefficient carries a `.conductivity` field and that the coupling is
resistors-in-series. Custom flux types for a layered column are out of
scope for this refactor.
"""
@inline function internal_flux_function(flux, phase_transitions, bottom_heat_boundary_condition)
    parameters = (flux = flux,
                  phase_transitions = phase_transitions,
                  bottom_heat_boundary_condition = bottom_heat_boundary_condition)

    return FluxFunction(flux_kernel(flux);
                        parameters,
                        top_temperature_dependent = true)
end

# Pass-through when the user has already assembled the `FluxFunction` wrapper.
@inline internal_flux_function(f::FluxFunction, phase_transitions, bottom_heat_boundary_condition) = f

"""
    flux_kernel(flux)

Return the kernel function that computes the slab's internal heat flux given
a raw flux-coefficient `flux`. This is a public extension point: users who
define a custom flux struct should add a method

```julia
ClimaSeaIce.SeaIceThermodynamics.flux_kernel(::MyFlux) = my_flux_kernel
```

where `my_flux_kernel(i, j, grid, Tu, clock, fields, parameters)` returns a
heat flux with `parameters.flux::MyFlux`.

Minimal example:

```julia
struct MyFlux{T}
    coefficient :: T
end

@inline function my_flux_kernel(i, j, grid, Tu, clock, fields, parameters)
    flux = parameters.flux
    return flux.coefficient * (fields.h[i, j, 1] - Tu)
end

ClimaSeaIce.SeaIceThermodynamics.flux_kernel(::MyFlux) = my_flux_kernel
```

Built-in dispatches:

- `ConductiveFlux` → `slab_internal_heat_flux` (single-layer Fourier)
- `IceSnowConductiveFlux` → `ice_snow_conductive_flux` (resistors in series)
- `Function` → returned directly (the function is its own kernel)
"""
@inline flux_kernel(::ConductiveFlux) = slab_internal_heat_flux
@inline flux_kernel(::IceSnowConductiveFlux) = ice_snow_conductive_flux
@inline flux_kernel(f::Function) = f

#####
##### Checkpointing
#####

Oceananigans.prognostic_state(therm::SlabThermodynamics) =
    (top_surface_temperature = prognostic_state(therm.top_surface_temperature),)

function Oceananigans.restore_prognostic_state!(therm::SlabThermodynamics, state)
    restore_prognostic_state!(therm.top_surface_temperature, state.top_surface_temperature)
    return therm
end

Oceananigans.restore_prognostic_state!(therm::SlabThermodynamics, ::Nothing) = nothing
