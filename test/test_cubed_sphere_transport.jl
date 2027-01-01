using Test
using LinearAlgebra: cross, dot, norm
using Oceananigans
using Oceananigans.MultiRegion: ConformalCubedSphereGrid
using Oceananigans.Utils: getregion
using Oceananigans.Units
using ClimaSeaIce

# On the cubed sphere the velocities `u`, `v` are the components of the vector along the grid lines.

cartesian(λ, φ) = [cosd(φ) * cosd(λ), cosd(φ) * sind(λ), sind(φ)]
unit_vector(a) = a ./ norm(a)
angle_from(x, c) = acosd(clamp(dot(x, c), -1, 1))

# Mean over the great circle arc from a to b of the component of V along the arc
function line_mean(V, a, b)
    Θ = atan(norm(cross(a, b)), dot(a, b))
    t = unit_vector(b .- dot(a, b) .* a)
    quadrature = ((-sqrt(3/5), 5/18), (0.0, 8/18), (sqrt(3/5), 5/18))
    return sum(quadrature) do (ξ, w)
        θ = Θ * (1 + ξ) / 2
        w * dot(V(cos(θ) .* a .+ sin(θ) .* t), -sin(θ) .* a .+ cos(θ) .* t)
    end
end

center_node(grid, i, j) = cartesian(grid.λᶜᶜᵃ[i, j], grid.φᶜᶜᵃ[i, j])
u_line_mean(V, grid, i, j) = line_mean(V, center_node(grid, i-1, j), center_node(grid, i, j))
v_line_mean(V, grid, i, j) = line_mean(V, center_node(grid, i, j-1), center_node(grid, i, j))

cubed_sphere(N) = ConformalCubedSphereGrid(CPU(), Float64; panel_size = (N, N, 1), z = (-100, 0),
                                           horizontal_direction_halo = 5, z_halo = 4,
                                           non_uniform_conformal_mapping = true)

# Line means of V on all panels, on faces where both neighbouring cells are within `radius` of `centre`
function line_mean_velocities(grid, V; centre = [0.0, 0.0, 1.0], radius = 360)
    u = Field{Face, Center, Nothing}(grid)
    v = Field{Center, Face, Nothing}(grid)
    for p in 1:6
        g = getregion(grid, p)
        N = size(g, 1)
        wet(i, j) = angle_from(center_node(g, i, j), centre) < radius
        for j in 1:N, i in 1:N
            getregion(u, p)[i, j, 1] = wet(i-1, j) && wet(i, j) ? u_line_mean(V, g, i, j) : 0
            getregion(v, p)[i, j, 1] = wet(i, j-1) && wet(i, j) ? v_line_mean(V, g, i, j) : 0
        end
    end
    ClimaSeaIce.fill_horizontal_vector_halo_regions!(u, v)
    return u, v
end

ice_volume(model) = sum(1:6) do p
    g = getregion(model.grid, p)
    N = size(g, 1)
    sum(g.Azᶜᶜᵃ[i, j] * getregion(model.ice_thickness, p)[i, j, 1] * getregion(model.ice_concentration, p)[i, j, 1] for i in 1:N, j in 1:N)
end

@testset "Cubed sphere sea ice: velocities across panel seams" begin
    N, H = 16, 5
    grid = cubed_sphere(N)
    axis = unit_vector([0.4, -0.7, 0.59])
    V(x) = cross(axis, x)
    u, v = line_mean_velocities(grid, V)

    # Halo points beyond the panel edges. The lines that enter the corner blocks, where three panels meet, are left out:
    # a u-line needs both of its cell centres in the same halo strip.
    for p in 1:6
        g = getregion(grid, p)
        beyond = vcat(2-H:0, N+1:N+H-1) # indices outside the panel
        u_halo = vcat([(i, j) for i in beyond, j in 1:N][:], [(i, j) for i in 2:N, j in beyond][:])
        v_halo = vcat([(i, j) for i in 1:N, j in beyond][:], [(i, j) for i in beyond, j in 2:N][:])
        @test maximum(abs(getregion(u, p)[i, j, 1] - u_line_mean(V, g, i, j)) for (i, j) in u_halo) < 1e-5
        @test maximum(abs(getregion(v, p)[i, j, 1] - v_line_mean(V, g, i, j)) for (i, j) in v_halo) < 1e-5
    end
end

@testset "Cubed sphere sea ice: transport in a closed domain ($timestepper)" for timestepper in (:ForwardEuler, :SplitRungeKutta3)
    N, radius = 16, 35
    for centre in (unit_vector([1.0, 0.2, 1.0]), [0.0, 0.0, 1.0]) # across a seam, across the panel mid-lines
        underlying = cubed_sphere(N)
        grid = ImmersedBoundaryGrid(underlying, GridFittedBottom((λ, φ) -> angle_from(cartesian(λ, φ), centre) < radius ? -100.0 : 10.0))
        R = getregion(underlying, 1).radius
        ocean(λ, φ) = angle_from(cartesian(λ, φ), centre) < radius
        inflow(x) = 0.5 .* (unit_vector([0.3, 0.5, 0.8]) .- dot(unit_vector([0.3, 0.5, 0.8]), x) .* x)
        u, v = line_mean_velocities(underlying, inflow; centre, radius)
        model = SeaIceModel(grid; velocities = (; u, v), ice_thermodynamics = nothing, dynamics = nothing,
                            advection = UpwindBiased(order = 1), timestepper)
        set!(model, h = (λ, φ) -> ocean(λ, φ) ? 2.0 : 0.0, ℵ = (λ, φ) -> ocean(λ, φ) ? 0.5 : 0.0)

        initial_volume = ice_volume(model)
        for n in 1:48
            time_step!(model, 1hour)
        end

        @test abs(ice_volume(model) / initial_volume - 1) < 1e-12
        for p in 1:6
            h = interior(getregion(model.ice_thickness, p))
            ℵ = interior(getregion(model.ice_concentration, p))
            @test all(h .≥ 0)
            @test all(0 .≤ ℵ .≤ 1)
            g = getregion(underlying, p)
            land = [!ocean(g.λᶜᶜᵃ[i, j], g.φᶜᶜᵃ[i, j]) for i in 1:N, j in 1:N]
            @test all(iszero, h[:, :, 1][land] .* ℵ[:, :, 1][land])
        end
    end
end

@testset "Cubed sphere sea ice: wind driven EVP over the pole and over a seam" begin
    N = 16
    maximum_speed = Float64[]

    for centre in ([0.0, 0.0, 1.0], unit_vector([1.0, 0.2, 1.0]))
        grid = cubed_sphere(N)

        # A cyclonic wind stress about `centre` on a cap of thick, compact ice
        function wind(x)
            s = angle_from(x, centre) / 10
            return 0.2 * s * exp((1 - s^2) / 2) .* unit_vector(cross(centre, x) .+ 1e-12)
        end

        τu, τv = line_mean_velocities(grid, x -> -wind(x)) # the top stress is an upward momentum flux
        dynamics = SeaIceMomentumEquation(grid;
                                          coriolis = nothing,
                                          rheology = ElastoViscoPlasticRheology(),
                                          solver = SplitExplicitSolver(grid; substeps = 120),
                                          top_momentum_stress = (; u = τu, v = τv),
                                          bottom_momentum_stress = SemiImplicitStress())
        model = SeaIceModel(grid; dynamics, ice_thermodynamics = nothing, timestepper = :ForwardEuler,
                            advection = UpwindBiased(order = 1))
        cap(λ, φ) = angle_from(cartesian(λ, φ), centre) < 25
        set!(model, h = (λ, φ) -> cap(λ, φ) ? 3.0 : 0.0, ℵ = (λ, φ) -> cap(λ, φ) ? 1.0 : 0.0)

        initial_volume = ice_volume(model)
        for n in 1:24
            time_step!(model, 1hour)
        end

        @test abs(ice_volume(model) / initial_volume - 1) < 1e-12
        u, v = model.velocities
        @test all(all(isfinite, interior(getregion(f, p))) for f in (u, v), p in 1:6)
        push!(maximum_speed, maximum(maximum(abs, interior(getregion(f, p))) for f in (u, v), p in 1:6))
    end

    # The same experiment, placed differently on the grid
    @test maximum_speed[1] > 0.05
    @test abs(maximum_speed[2] / maximum_speed[1] - 1) < 0.1
end

@testset "Cubed sphere sea ice: EVP momentum beside a coast on a panel edge and through the pole" begin
    N = 16
    # water on one side of a straight coast, within `radius` of `centre`; the wind blows toward the coast
    basins = ((unit_vector([0.72, 0.1, 0.70]), 25, x -> x[3] ≥ abs(x[1]), unit_vector([1.0, 0.0, -1.0])),
              (unit_vector([0.0, 0.35, 1.0]),  30, x -> x[2] ≥ 0,         [0.0, -1.0, 0.0]))

    for (centre, radius, water_side, toward_coast) in basins
        water(λ, φ) = angle_from(cartesian(λ, φ), centre) < radius && water_side(cartesian(λ, φ))
        underlying = cubed_sphere(N)
        grid = ImmersedBoundaryGrid(underlying, GridFittedBottom((λ, φ) -> water(λ, φ) ? -100.0 : 10.0))

        wind(x) = 0.2 .* unit_vector(toward_coast .- dot(toward_coast, x) .* x)
        τu, τv = line_mean_velocities(underlying, x -> -wind(x))
        dynamics = SeaIceMomentumEquation(grid;
                                          coriolis = HydrostaticSphericalCoriolis(),
                                          rheology = ElastoViscoPlasticRheology(),
                                          solver = SplitExplicitSolver(grid; substeps = 120),
                                          top_momentum_stress = (; u = τu, v = τv),
                                          bottom_momentum_stress = SemiImplicitStress())
        model = SeaIceModel(grid; dynamics, ice_thermodynamics = nothing, timestepper = :ForwardEuler,
                            advection = UpwindBiased(order = 1))
        set!(model, h = (λ, φ) -> water(λ, φ) ? 2.0 : 0.0, ℵ = (λ, φ) -> water(λ, φ) ? 0.9 : 0.0)

        initial_volume = ice_volume(model)
        for n in 1:24
            time_step!(model, 1hour)
        end

        @test abs(ice_volume(model) / initial_volume - 1) < 1e-12
        u, v = model.velocities
        for p in 1:6
            g = getregion(underlying, p)
            wet = [water(g.λᶜᶜᵃ[i, j], g.φᶜᶜᵃ[i, j]) for i in 1:N, j in 1:N]
            h = interior(getregion(model.ice_thickness, p))[:, :, 1]
            ℵ = interior(getregion(model.ice_concentration, p))[:, :, 1]
            uᵖ, vᵖ = interior(getregion(u, p)), interior(getregion(v, p))
            @test all(h .≥ 0) && all(0 .≤ ℵ .≤ 1)
            @test all(iszero, (h .* ℵ)[.!wet])
            @test all(isfinite, uᵖ) && all(isfinite, vᵖ)
            # no flow through faces with land on one side
            @test all(iszero(uᵖ[i, j, 1]) for i in 2:N, j in 1:N if wet[i-1, j] != wet[i, j])
            @test all(iszero(vᵖ[i, j, 1]) for i in 1:N, j in 2:N if wet[i, j-1] != wet[i, j])
        end
    end
end
