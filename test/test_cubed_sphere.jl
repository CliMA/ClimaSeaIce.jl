using ClimaSeaIce
using Oceananigans
using Oceananigans.Grids: inactive_cell
using Oceananigans.MultiRegion: ConformalCubedSphereGrid
using Oceananigans.TimeSteppers: time_step!
using Oceananigans.Utils: getregion
using Test

@testset "Cubed-sphere slab thermodynamics" begin
    grid = ConformalCubedSphereGrid(CPU(), Float32; panel_size=(12, 12, 1), z=(-1, 0),
                                   horizontal_direction_halo=3, z_halo=1)

    for timestepper in (:ForwardEuler, :SplitRungeKutta3)
        T = Field{Center, Center, Nothing}(grid)
        for r in 1:6
            set!(getregion(T, r), -Float32(r))
        end
        ice_thermodynamics = sea_ice_slab_thermodynamics(grid; top_heat_boundary_condition=PrescribedTemperature(T.data))
        model = SeaIceModel(grid; timestepper, ice_thermodynamics)
        set!(model; h=1, ℵ=1)
        time_step!(model, 600)
        @test model.clock.iteration == 1
        @test model.clock.time == 600
        previous = 1f0

        for r in 1:6
            h = interior(getregion(model.ice_thickness, r))
            @test all(==(first(h)), h)
            @test all(isfinite, h)
            @test minimum(h) > previous
            previous = maximum(h)
        end
    end
end

@testset "FluxFunction with Field parameters on a cubed sphere" begin
    grid = ConformalCubedSphereGrid(CPU(), Float32; panel_size=(12, 12, 1), z=(-1, 0),
                                   horizontal_direction_halo=3, z_halo=1)
    Q = Field{Center, Center, Nothing}(grid)
    for r in 1:6
        set!(getregion(Q, r), 100f0 * r)
    end
    @inline flux(i, j, grid, T, clock, fields, p) = @inbounds p.Q[i, j, 1]

    for timestepper in (:ForwardEuler, :SplitRungeKutta3)
        with_function = SeaIceModel(grid; timestepper, top_heat_flux=FluxFunction(flux; parameters=(; Q)))
        with_field = SeaIceModel(grid; timestepper, top_heat_flux=Q)
        for model in (with_function, with_field)
            set!(model; h=1, ℵ=1)
            time_step!(model, 600)
        end

        h = [interior(getregion(with_function.ice_thickness, r)) for r in 1:6]
        @test h == [interior(getregion(with_field.ice_thickness, r)) for r in 1:6]
        @test allunique(first.(h))
    end
end

@testset "Ice and snow on a cubed sphere with immersed land" begin
    cube = ConformalCubedSphereGrid(CPU(), Float32; panel_size=(12, 12, 4), z=(-40, 0),
                                   horizontal_direction_halo=3, z_halo=2)
    bottom(λ, φ) = φ > 45 ? 0f0 : -40f0
    grid = ImmersedBoundaryGrid(cube, GridFittedBottom(bottom); active_cells_map=false)
    snow_thermodynamics = snow_slab_thermodynamics(grid)
    model = SeaIceModel(grid; snow_thermodynamics, snowfall=1f-5)
    set!(model; h=1, ℵ=1, hs=0.1)
    time_step!(model, 60)

    for r in 1:6
        h = interior(getregion(model.ice_thickness, r))
        hs = interior(getregion(model.snow_thickness, r))
        @test all(isfinite, h)
        @test all(isfinite, hs)
        panel = getregion(grid, r)
        land = [inactive_cell(i, j, size(panel, 3), panel) for i in axes(h, 1), j in axes(h, 2)]
        @test (h[:, :, 1] .== 0) == land
        @test (hs[:, :, 1] .== 0) == land
        @test all(>(0.1f0), hs[:, :, 1][.!land])
    end
    @test any(r -> any(iszero, interior(getregion(model.ice_thickness, r))), 1:6)
    @test any(r -> any(>(0), interior(getregion(model.ice_thickness, r))), 1:6)
    @test SeaIceMomentumEquation(grid) isa SeaIceMomentumEquation
end
