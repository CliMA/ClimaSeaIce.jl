using Test
using Oceananigans
using Oceananigans.BoundaryConditions: fill_halo_regions!
using Oceananigans.MultiRegion: ConformalCubedSphereGrid
using Oceananigans.Utils: getregion
using ClimaSeaIce

# With a volume flux operator the velocities `u`, `v` are line means, and the ice is transported by the velocities normal
# to the faces. A model on such a grid, given the line means, must therefore agree
# with a model on the grid without the operator that is given the normal velocities.
@static if isdefined(Oceananigans.MultiRegion, :compute_face_normal_velocities!)
    using Oceananigans.MultiRegion: StarVolumeFlux, compute_face_normal_velocities!

    sphere(N; kw...) = ConformalCubedSphereGrid(CPU(), Float64; panel_size = (N, N, 1), z = (-100, 0),
                                                horizontal_direction_halo = 5, z_halo = 4,
                                                non_uniform_conformal_mapping = true, kw...)

    # Arbitrary smooth line means, set panel by panel, and the normal velocities that go with them
    function velocity_pairs(plain, star, speed)
        pair(grid) = (u = Field{Face, Center, Nothing}(grid), v = Field{Center, Face, Nothing}(grid))
        lines, normals, given = pair(star), pair(star), pair(plain)
        for p in 1:6
            g = getregion(star, p)
            N = size(g, 1)
            for j in 1:N, i in 1:N
                getregion(lines.u, p)[i, j, 1] = speed * cosd(g.φᶠᶜᵃ[i, j]) * cosd(g.λᶠᶜᵃ[i, j] - 40)
                getregion(lines.v, p)[i, j, 1] = speed * sind(g.λᶜᶠᵃ[i, j] + 2 * g.φᶜᶠᵃ[i, j])
            end
        end
        ClimaSeaIce.fill_horizontal_vector_halo_regions!(lines.u, lines.v)
        compute_face_normal_velocities!(normals.u, normals.v, lines.u, lines.v)
        for p in 1:6, (to, from) in zip(given, normals)
            parent(getregion(to, p)) .= parent(getregion(from, p))
        end
        return lines, given
    end

    thickness(λ, φ) = 1 + cosd(φ) * cosd(λ - 45) / 2
    concentration(λ, φ) = 0.5 + cosd(φ) * sind(λ) / 4

    largest_difference(a, b) = maximum(maximum(abs, interior(getregion(a, p)) .- interior(getregion(b, p))) for p in 1:6)

    @testset "Cubed sphere sea ice: transport by face-normal velocities ($timestepper)" for timestepper in (:ForwardEuler, :SplitRungeKutta3)
        plain, star = sphere(12), sphere(12; volume_flux_operator = StarVolumeFlux())
        lines, normals = velocity_pairs(plain, star, 0.5)

        models = map(((star, lines), (plain, normals))) do (grid, velocities)
            model = SeaIceModel(grid; velocities, ice_thermodynamics = nothing, dynamics = nothing,
                                advection = UpwindBiased(order = 1), timestepper)
            set!(model, h = thickness, ℵ = concentration)
            for n in 1:3
                time_step!(model, 3600)
            end
            return model
        end

        @test largest_difference(models[1].ice_thickness, models[2].ice_thickness) < 1e-12
        @test largest_difference(models[1].ice_concentration, models[2].ice_concentration) < 1e-12
    end
end
