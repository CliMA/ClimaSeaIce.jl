"""
    ColumnEnergyThermodynamics(grid; kwargs...)

One-dimensional column thermodynamics with prognostic internal energy, prescribed or prognostic bulk salinity, and
diagnostic temperature, liquid fraction, brine salinity, and thermodynamic derivatives. `nonlinear_solver` holds the
maximum iteration count, the relative energy-change tolerance, and the relaxation of the coupled implicit energy and
surface solve.
"""
struct ColumnEnergyThermodynamics{R, SC, ET, ST, SW, BC, F, A, S, N}
    relation :: R
    salinity_closure :: SC
    energy_transport :: ET
    salinity_transport :: ST
    shortwave_absorption :: SW
    heat_boundary_conditions :: BC
    fields :: F
    auxiliary :: A
    solver :: S
    nonlinear_solver :: N
end

Base.summary(::ColumnEnergyThermodynamics) = "ColumnEnergyThermodynamics"

function Base.show(io::IO, thermodynamics::ColumnEnergyThermodynamics)
    print(io, "ColumnEnergyThermodynamics", '\n')
    print(io, "├── relation: ", summary(thermodynamics.relation), '\n')
    print(io, "├── salinity_closure: ", summary(thermodynamics.salinity_closure), '\n')
    print(io, "├── energy_transport: ", summary(thermodynamics.energy_transport), '\n')
    print(io, "├── salinity_transport: ", summary(thermodynamics.salinity_transport), '\n')
    print(io, "└── shortwave_absorption: ", summary(thermodynamics.shortwave_absorption))
end

Adapt.@adapt_structure ColumnEnergyThermodynamics

@kernel function _set_column_field!(field, grid, profile)
    i, j, k = @index(Global, NTuple)
    rᵇ = rnode(i, j, 1, grid, Center(), Center(), Face())
    ζ  = (rnode(i, j, k, grid, Center(), Center(), Center()) - rᵇ) / grid.Lz
    @inbounds field[i, j, k] = profile(ζ)
end

# Functions are evaluated at the normalized height above the ice base, ζ ∈ [0, 1].
function set_column_field!(field, profile::Function)
    grid = field.grid
    # Every cell, not `:xyz`: an active-cells map would skip cells that can still hold initial ice.
    launch!(architecture(grid), grid, size(grid), _set_column_field!, field, grid, profile)
    return nothing
end

set_column_field!(field, value) = set!(field, value)

function ColumnEnergyThermodynamics(grid;
                                    relation = QuadraticLiquidusEnergyRelation(eltype(grid)),
                                    salinity_closure = PrognosticBulkSalinity(),
                                    energy_transport = ConductiveTemperatureTransport(eltype(grid)),
                                    salinity_transport = NoSalinityTransport(),
                                    shortwave_absorption = NoShortwaveAbsorption(),
                                    heat_boundary_conditions = (top = FluxBoundary(), bottom = FluxBoundary()),
                                    nonlinear_solver = default_column_nonlinear_solver(eltype(grid)))

    fields = (internal_energy                 = CenterField(grid),
              bulk_salinity                   = CenterField(grid),
              temperature                     = CenterField(grid),
              liquid_fraction                 = CenterField(grid),
              brine_salinity                  = CenterField(grid),
              temperature_energy_derivative   = CenterField(grid),
              temperature_salinity_derivative = CenterField(grid))

    surface_fluxes = (heat        = Field{Center, Center, Nothing}(grid),
                      conductance = Field{Center, Center, Nothing}(grid),
                      ice_melt    = Field{Center, Center, Nothing}(grid),
                      snow_melt   = Field{Center, Center, Nothing}(grid),
                      residual    = Field{Center, Center, Nothing}(grid))

    auxiliary = (thermal_conductivity = ZFaceField(grid),
                 shortwave_flux       = ZFaceField(grid),
                 rhs                  = CenterField(grid),
                 lower_diagonal       = CenterField(grid),
                 diagonal             = CenterField(grid),
                 upper_diagonal       = CenterField(grid),
                 start_energy         = CenterField(grid),
                 previous_energy      = CenterField(grid),
                 surface_temperature  = Field{Center, Center, Nothing}(grid),
                 bottom_external_flux = Field{Center, Center, Nothing}(grid),
                 surface_fluxes)

    solver = BatchedTridiagonalSolver(grid; auxiliary.lower_diagonal, auxiliary.diagonal, auxiliary.upper_diagonal,
                                      tridiagonal_direction = ZDirection())

    if salinity_closure isa PrescribedBulkSalinity && !isnothing(salinity_closure.profile)
        set_column_field!(fields.bulk_salinity, salinity_closure.profile)
    end

    return ColumnEnergyThermodynamics(relation, salinity_closure, energy_transport, salinity_transport, shortwave_absorption,
                                      heat_boundary_conditions, fields, auxiliary, solver, nonlinear_solver)
end

default_column_nonlinear_solver(FT) = (maximum_iterations = 100,
                                       relative_tolerance = max(convert(FT, 1e-8), 4eps(FT)),
                                       relaxation = convert(FT, 1//2))

"""
    prescribed_salinity_enthalpy_thermodynamics(grid; salinity_profile = 0, kwargs...)

Construct `ColumnEnergyThermodynamics` with prescribed bulk salinity and prognostic internal energy.
"""
function prescribed_salinity_enthalpy_thermodynamics(grid; salinity_profile = 0, kw...)
    return ColumnEnergyThermodynamics(grid; salinity_closure = PrescribedBulkSalinity(salinity_profile), salinity_transport = NoSalinityTransport(), kw...)
end

"""
    evolving_salinity_mushy_thermodynamics(grid; kwargs...)

Construct `ColumnEnergyThermodynamics` with prognostic internal energy and prognostic bulk salinity.
"""
function evolving_salinity_mushy_thermodynamics(grid; energy_transport = ConductiveTemperatureTransport(eltype(grid)),
                                                salinity_transport = BulkSalinityDiffusion(eltype(grid)), kw...)
    return ColumnEnergyThermodynamics(grid; salinity_closure = PrognosticBulkSalinity(), energy_transport, salinity_transport, kw...)
end

# `bulk_salinity` stays verbose because `S` is the model's `ice_salinity` in `fields(model)`.
function Oceananigans.fields(thermodynamics::ColumnEnergyThermodynamics)
    Φ = thermodynamics.fields
    return (E    = Φ.internal_energy,
            T    = Φ.temperature,
            ϕ    = Φ.liquid_fraction,
            Sₗ   = Φ.brine_salinity,
            ∂E_T = Φ.temperature_energy_derivative,
            ∂S_T = Φ.temperature_salinity_derivative,
            bulk_salinity = Φ.bulk_salinity)
end

function Oceananigans.prognostic_fields(thermodynamics::ColumnEnergyThermodynamics)
    E = thermodynamics.fields.internal_energy
    if thermodynamics.salinity_closure isa PrognosticBulkSalinity
        return (; E, bulk_salinity = thermodynamics.fields.bulk_salinity)
    else
        return (; E)
    end
end

"""
    set!(thermodynamics::ColumnEnergyThermodynamics; E, bulk_salinity, T)

Set the column fields from numbers, fields, or functions of the normalized height above the ice base, `ζ ∈ [0, 1]`.
Setting `T` without `E` computes `E` from `T` and the bulk salinity; the diagnostic fields follow from `E` and the bulk
salinity.
"""
function Oceananigans.Fields.set!(thermodynamics::ColumnEnergyThermodynamics; E = nothing, bulk_salinity = nothing, T = nothing)
    Φ = thermodynamics.fields
    isnothing(E)             || set_column_field!(Φ.internal_energy, E)
    isnothing(bulk_salinity) || set_column_field!(Φ.bulk_salinity, bulk_salinity)
    isnothing(T)             || set_column_field!(Φ.temperature, T)

    energy_from_temperature = !isnothing(T) && isnothing(E)
    energy_from_temperature && compute_column_internal_energy!(thermodynamics)
    (energy_from_temperature || !isnothing(E)) && compute_column_thermodynamic_diagnostics!(thermodynamics)

    return nothing
end

Oceananigans.prognostic_state(thermodynamics::ColumnEnergyThermodynamics) = prognostic_state(prognostic_fields(thermodynamics))

function Oceananigans.restore_prognostic_state!(thermodynamics::ColumnEnergyThermodynamics, state)
    restore_prognostic_state!(prognostic_fields(thermodynamics), state)
    return thermodynamics
end

Oceananigans.restore_prognostic_state!(::ColumnEnergyThermodynamics, ::Nothing) = nothing
