using Test
using Oceananigans
using Oceananigans.BoundaryConditions: fill_halo_regions!
using Oceananigans.MultiRegion: ConformalCubedSphereGrid
using Oceananigans.Utils: getregion
using ClimaSeaIce
using ClimaSeaIce.SeaIceThermodynamics: snow_slab_thermodynamics

@testset "ConformalCubedSphereGrid sea ice" begin
    @testset "Symmetric stress tensor halo fill" begin
        Nc, Hc = 6, 3
        grid = ConformalCubedSphereGrid(CPU(), Float64;
                                        panel_size = (Nc, Nc, 1), z = (-100, 0),
                                        horizontal_direction_halo = Hc, z_halo = 1,
                                        non_uniform_conformal_mapping = true)

        a₁  = Field{Center, Center, Nothing}(grid)
        a₂  = Field{Center, Center, Nothing}(grid)
        b₁  = Field{Face, Face, Nothing}(grid)
        b₂  = Field{Face, Face, Nothing}(grid)
        σ₁₁ = Field{Center, Center, Nothing}(grid)
        σ₂₂ = Field{Center, Center, Nothing}(grid)
        σ₁₂ = Field{Face, Face, Nothing}(grid)

        for r in 1:6
            for j in 1:Nc, i in 1:Nc
                v1 = 1.1 + 0.17 * i - 0.13 * j + 0.7 * r
                v2 = -0.9 + 0.23 * i + 0.19 * j - 0.4 * r
                getregion(a₁, r)[i, j, 1]  = v1
                getregion(a₂, r)[i, j, 1]  = v2
                getregion(σ₁₁, r)[i, j, 1] = v1 * v1
                getregion(σ₂₂, r)[i, j, 1] = v2 * v2

                f1 = 0.7 - 0.11 * i + 0.29 * j + 0.5 * r
                f2 = 1.3 + 0.31 * i - 0.07 * j - 0.6 * r
                getregion(b₁, r)[i, j, 1]  = f1
                getregion(b₂, r)[i, j, 1]  = f2
                getregion(σ₁₂, r)[i, j, 1] = f1 * f2
            end
        end

        fill_halo_regions!(a₁, a₂; signed = true)
        fill_halo_regions!(b₁, b₂; signed = true)
        ClimaSeaIce.fill_stress_halo_regions!(σ₁₁, σ₂₂, σ₁₂)

        for r in 1:6
            for i in vcat(1-Hc:0, Nc+1:Nc+Hc), j in 1:Nc
                @test getregion(σ₁₁, r)[i, j, 1] ≈ getregion(a₁, r)[i, j, 1]^2 atol=1e-13
                @test getregion(σ₂₂, r)[i, j, 1] ≈ getregion(a₂, r)[i, j, 1]^2 atol=1e-13
            end
            for i in 1:Nc, j in vcat(1-Hc:0, Nc+1:Nc+Hc)
                @test getregion(σ₁₁, r)[i, j, 1] ≈ getregion(a₁, r)[i, j, 1]^2 atol=1e-13
                @test getregion(σ₂₂, r)[i, j, 1] ≈ getregion(a₂, r)[i, j, 1]^2 atol=1e-13
            end
            for i in vcat(1-Hc:0, Nc+1:Nc+Hc), j in 1:Nc+1
                iseven(r) && i == Nc + 1 && j == 1 && continue
                @test getregion(σ₁₂, r)[i, j, 1] ≈ getregion(b₁, r)[i, j, 1] * getregion(b₂, r)[i, j, 1] atol=1e-13
            end
            for i in 1:Nc+1, j in vcat(1-Hc:0, Nc+1:Nc+Hc)
                isodd(r) && i == 1 && j == Nc + 1 && continue
                @test getregion(σ₁₂, r)[i, j, 1] ≈ getregion(b₁, r)[i, j, 1] * getregion(b₂, r)[i, j, 1] atol=1e-13
            end
        end
    end

    @testset "EVP dynamics + slab thermodynamics on immersed ConformalCubedSphereGrid ($timestepper)" for timestepper in (:ForwardEuler, :SplitRungeKutta3)
        underlying = ConformalCubedSphereGrid(CPU(), Float64;
                                              panel_size = (8, 8, 2), z = (-100, 0),
                                              horizontal_direction_halo = 5, z_halo = 2,
                                              non_uniform_conformal_mapping = true)
        grid = ImmersedBoundaryGrid(underlying, GridFittedBottom((λ, φ) -> φ < -75 ? 10.0 : -100.0))

        Tu = Field{Center, Center, Nothing}(grid)
        set!(Tu, -10.0)
        ice_thermodynamics = SlabThermodynamics(grid; top_heat_boundary_condition = PrescribedTemperature(Tu.data))
        snow_thermodynamics = snow_slab_thermodynamics(grid)

        τˣ = Field{Face, Center, Nothing}(grid)
        τʸ = Field{Center, Face, Nothing}(grid)
        set!(τˣ, 0.05)
        set!(τʸ, -0.02)

        uₒ = Field{Face, Center, Nothing}(grid)
        vₒ = Field{Center, Face, Nothing}(grid)
        bottom_stress = SemiImplicitStress(; uₑ = uₒ, vₑ = vₒ)

        dynamics = SeaIceMomentumEquation(grid;
                                          coriolis = HydrostaticSphericalCoriolis(),
                                          rheology = ElastoViscoPlasticRheology(),
                                          solver = SplitExplicitSolver(grid; substeps = 10),
                                          top_momentum_stress = (; u = τˣ, v = τʸ),
                                          bottom_momentum_stress = bottom_stress)

        model = SeaIceModel(grid;
                            timestepper,
                            ice_thermodynamics,
                            snow_thermodynamics,
                            dynamics,
                            advection = WENO(order = 5))

        set!(model, h = (λ, φ) -> φ > 50 ? 1.5 : 0.0, ℵ = (λ, φ) -> φ > 50 ? 0.8 : 0.0)

        # A quarter turn on the west edge of panel 1 maps (uₒ, vₒ) to (vₒ, -uₒ).
        for speed in (0.1, 0.2, 0.0)
            set!(uₒ, speed)
            set!(vₒ, 2speed)
            time_step!(model, 60.0)
            @test getregion(uₒ, 1)[0, 2, 1] == 2speed
            @test getregion(vₒ, 1)[0, 2, 1] == -speed
        end

        max_u = 0.0
        for r in 1:6
            h_r = interior(getregion(model.ice_thickness, r))
            ℵ_r = interior(getregion(model.ice_concentration, r))
            u_r = interior(getregion(model.velocities.u, r))
            v_r = interior(getregion(model.velocities.v, r))
            @test all(isfinite, h_r) && all(h_r .≥ 0)
            @test all(isfinite, ℵ_r) && all(0 .≤ ℵ_r .≤ 1)
            @test all(isfinite, u_r) && all(isfinite, v_r)
            max_u = max(max_u, maximum(abs, u_r))
        end
        @test max_u > 0
    end
end
