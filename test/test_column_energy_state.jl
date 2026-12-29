using ClimaSeaIce.SeaIceThermodynamics:
    BulkSalinityDiffusion,
    ConductiveTemperatureTransport,
    FixedDrainedIceSalinityProfile,
    FluxBoundary,
    QuadraticLiquidusEnergyRelation,
    SeaIceVerticalDiscretization,
    brine_salinity,
    evolving_salinity_mushy_thermodynamics,
    initialize_column_interfaces!,
    internal_energy,
    liquid_fraction,
    prescribed_salinity_enthalpy_thermodynamics

using ClimaSeaIce: SeaIceModel
using Oceananigans
using Oceananigans.Fields: interior, set!
using Oceananigans: fields, prognostic_fields, prognostic_state, restore_prognostic_state!
using Test

@testset "Fixed drained-ice salinity profile on a column grid" begin
    profile = FixedDrainedIceSalinityProfile(Float64)

    # A regional or global ice column has two active horizontal coordinates.
    grid = RectilinearGrid(Float64; size = (2, 2, 8), x = (0, 1), y = (0, 1),
                           z = SeaIceVerticalDiscretization((0, 1)),
                           topology = (Bounded, Bounded, Bounded))
    thermodynamics = prescribed_salinity_enthalpy_thermodynamics(grid; salinity_profile = profile)
    salinity = interior(thermodynamics.fields.bulk_salinity)
    for k in 1:8
        expected = profile((k - 0.5) / 8)
        @test maximum(abs.(salinity[:, :, k] .- expected)) < 1e-14
    end
    @test salinity[1, 1, 1] > salinity[1, 1, 8] # saltier at the ice base

    set!(thermodynamics; bulk_salinity = 0.0)
    set!(thermodynamics; bulk_salinity = profile)
    salinity = interior(thermodynamics.fields.bulk_salinity)
    @test maximum(abs.(salinity[:, :, 8] .- profile(7.5 / 8))) < 1e-14

    # The profile follows the normalized ice depth after the interfaces move from [0, 1] to [-2, 0].
    ice_thickness = Field{Center, Center, Nothing}(grid)
    set!(ice_thickness, 2.0)
    initialize_column_interfaces!(grid, ice_thickness)
    set!(thermodynamics; bulk_salinity = profile)
    salinity = interior(thermodynamics.fields.bulk_salinity)
    for k in 1:8
        @test maximum(abs.(salinity[:, :, k] .- profile((k - 0.5) / 8))) < 1e-14
    end

    # Initial ice can occupy cells that an active-cells map skips, so the profile fills every cell.
    inactive_first_cell(x, y, z) = x < 0.5 && y < 0.5
    masked_grid = ImmersedBoundaryGrid(grid, GridFittedBoundary(inactive_first_cell); active_cells_map = true)
    masked_thermodynamics = prescribed_salinity_enthalpy_thermodynamics(masked_grid; salinity_profile = profile)
    masked_salinity = interior(masked_thermodynamics.fields.bulk_salinity)
    for k in 1:8
        @test maximum(abs.(masked_salinity[:, :, k] .- profile((k - 0.5) / 8))) < 1e-14
    end
end

@testset "Column energy thermodynamics fields and state" begin
    grid = RectilinearGrid(size = 4, z = SeaIceVerticalDiscretization((0, 1)), topology = (Flat, Flat, Bounded))
    relation = QuadraticLiquidusEnergyRelation(Float64)

    fixed = prescribed_salinity_enthalpy_thermodynamics(grid;
        relation,
        salinity_profile = 5.0,
        energy_transport = ConductiveTemperatureTransport(conductivity = 2.0),
        heat_boundary_conditions = (top = FluxBoundary(), bottom = FluxBoundary()))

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
        heat_boundary_conditions = (top = FluxBoundary(), bottom = FluxBoundary()))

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
