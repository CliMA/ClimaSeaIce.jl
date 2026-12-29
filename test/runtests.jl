using Test

using Oceananigans
using ClimaSeaIce
using ClimaSeaIce.EnthalpyMethodSeaIceModels: EnthalpyMethodSeaIceModel, MolecularDiffusivity

TEST_GROUP = get(ENV, "TEST_GROUP", "all")

if TEST_GROUP == "all" || TEST_GROUP == "enthalpy"
    κ = 1e-5
    grid = RectilinearGrid(size=3, z=(-3, 0), topology=(Flat, Flat, Bounded))
    closure = MolecularDiffusivity(grid, κ_ice=κ, κ_water=κ)
    model = EnthalpyMethodSeaIceModel(; grid, closure)

    @test model isa EnthalpyMethodSeaIceModel

    # Test that it runs
    simulation = Simulation(model; Δt = 0.1 / κ, stop_iteration=3)

    @test begin
        try
            run!(simulation)
            true
        catch
            false
        end
    end
end

if TEST_GROUP == "all" || TEST_GROUP == "advection"
    include("test_sea_ice_advection.jl")
end

if TEST_GROUP == "all" || TEST_GROUP == "basal_stress"
    include("test_landfast_basal_stress.jl")
end

if TEST_GROUP == "all" || TEST_GROUP == "lateral_boundary_conditions"
    include("test_lateral_boundary_conditions.jl")
end

if TEST_GROUP == "all" || TEST_GROUP == "timestepping"
    include("test_time_stepping.jl")
    include("test_free_surface_term.jl")
    include("test_boundary_time_series.jl")
    include("test_open_boundary_reservoir.jl")
end

if TEST_GROUP == "all" || TEST_GROUP == "vertical_grid"
    include("test_vertical_grid_invariance.jl")
end

if TEST_GROUP == "all" || TEST_GROUP == "checkpointing"
    include("test_checkpointing.jl")
end

if TEST_GROUP == "all" || TEST_GROUP == "snow"
    include("test_snow_thermodynamics.jl")
end

if TEST_GROUP == "all" || TEST_GROUP == "mass_fluxes"
    include("test_thermodynamic_mass_fluxes.jl")
end

if TEST_GROUP == "all" || TEST_GROUP == "energy_conservation"
    include("test_energy_conservation.jl")
    include("test_rheology_energy_budget.jl")
end

if TEST_GROUP == "all" || TEST_GROUP == "column_energy"
    include("column_energy_test_utils.jl")
    include("test_column_energy_relations.jl")
    include("test_column_energy_state.jl")
    include("test_column_energy_heat_solve.jl")
    include("test_column_energy_surface_balance.jl")
    include("test_column_energy_model.jl")
    include("test_column_energy_transport.jl")
end

if TEST_GROUP == "all" || TEST_GROUP == "netcdf"
    include("test_netcdf_writer.jl")
end

if TEST_GROUP == "all" || TEST_GROUP == "extended_halo"
    include("test_extended_halo_copies.jl")
end

if TEST_GROUP == "all" || TEST_GROUP == "distributed"
    include("test_distributed_sea_ice.jl")
end

if TEST_GROUP == "all" || TEST_GROUP == "quality_assurance"
    include("test_quality_assurance.jl")
end
