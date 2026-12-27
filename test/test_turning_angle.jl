using ClimaSeaIce
using ClimaSeaIce.SeaIceDynamics: SeaIceMomentumEquation, SemiImplicitStress, StressBalanceFreeDrift,
                                  ExplicitSolver, SplitExplicitSolver
using ClimaSeaIce.Rheologies: ElastoViscoPlasticRheology
using Oceananigans
using Oceananigans.Architectures: on_architecture
using Test

function wind_stress_fields(grid, τ₀)
    τx = Field{Face, Center, Nothing}(grid)
    τy = Field{Center, Face, Nothing}(grid)
    set!(τx, τ₀)
    return (u = τx, v = τy)
end

# Ice velocity balancing a uniform top stress (τ₀, 0) against ocean drag rotated by θ
function analytic_free_drift(τ₀, θ, ρₑ, Cᴰ)
    speed = sqrt(τ₀ / (ρₑ * Cᴰ))
    return -speed * cos(θ), speed * sin(θ)
end

function wind_driven_ice(grid; θ, solver, rheology = nothing, Nt = 400, Δt = 60, ℵ = 1)
    τₐ = wind_stress_fields(grid, 0.1)
    τₒ = SemiImplicitStress(Cᴰ = 5.5e-3, θ = θ)
    free_drift = StressBalanceFreeDrift(τₐ, τₒ)
    dynamics = SeaIceMomentumEquation(grid; top_momentum_stress = τₐ, bottom_momentum_stress = τₒ,
                                      free_drift, rheology, solver)
    model = SeaIceModel(grid; dynamics, ice_thermodynamics = nothing, advection = nothing)
    set!(model, h = 1, ℵ = ℵ)

    for _ in 1:Nt
        time_step!(model, Δt)
    end

    u, v = model.velocities
    return on_architecture(CPU(), interior(u)), on_architecture(CPU(), interior(v))
end

periodic_grid(arch = CPU()) = RectilinearGrid(arch; size = (8, 8), x = (0, 8e4), y = (0, 8e4),
                                               topology = (Periodic, Periodic, Flat))

latitude_longitude_grid(arch = CPU()) = LatitudeLongitudeGrid(arch; size = (8, 8), longitude = (0, 40), latitude = (-40, 40),
                                                               topology = (Periodic, Bounded, Flat))

@testset "Ocean drag turning angle" begin
    @info "Testing the SemiImplicitStress turning angle..."

    θ = deg2rad(25)
    u★, v★ = analytic_free_drift(0.1, θ, 1026, 5.5e-3)

    @testset "SemiImplicitStress stores θ" begin
        @test SemiImplicitStress().θ == 0
        @test SemiImplicitStress(θ = θ).θ == θ
    end

    for solver in (ExplicitSolver(), SplitExplicitSolver(periodic_grid(); substeps = 20))
        @testset "Steady wind-driven drift with $(nameof(typeof(solver)))" begin
            u, v = wind_driven_ice(periodic_grid(); θ, solver)
            @test all(isfinite, u) && all(isfinite, v)
            @test all(isapprox.(u, u★; rtol = 1e-3))
            @test all(isapprox.(v, v★; rtol = 1e-3))

            u, v = wind_driven_ice(periodic_grid(); θ = 0, solver)
            @test all(isapprox.(u, -sqrt(0.1 / (1026 * 5.5e-3)); rtol = 1e-3))
            @test all(iszero, v)
        end
    end

    @testset "Turning angle with an EVP rheology" begin
        solver = SplitExplicitSolver(periodic_grid(); substeps = 20)
        u, v = wind_driven_ice(periodic_grid(); θ, solver, rheology = ElastoViscoPlasticRheology(), Nt = 2000)
        @test all(isapprox.(u, u★; rtol = 1e-3))
        @test all(isapprox.(v, v★; rtol = 1e-3))
    end

    @testset "Free drift turns with θ" begin
        u, v = wind_driven_ice(periodic_grid(); θ, solver = ExplicitSolver(), Nt = 1, ℵ = 1e-4)
        @test all(isapprox.(u, u★; rtol = 1e-6))
        @test all(isapprox.(v, v★; rtol = 1e-6))
    end

    @testset "θ changes sign across the equator" begin
        grid = latitude_longitude_grid()
        u, v = wind_driven_ice(grid; θ, solver = ExplicitSolver(), Nt = 1, ℵ = 1e-4)
        Ny = size(grid, 2)
        φᶠ = φnodes(grid, Face())[2:Ny]
        @test all(sign.(v[1, 2:Ny, 1]) .== sign.(φᶠ))
        @test all(isapprox.(u, u★; rtol = 1e-6))
    end
end
