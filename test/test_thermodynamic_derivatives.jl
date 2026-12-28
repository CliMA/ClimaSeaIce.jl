using Test
using Enzyme
using ClimaSeaIce.SeaIceThermodynamics: ice_volume_update, ProportionalEvolution

@testset "Derivatives of ice_volume_update at zero volume tendency" begin
    thermodynamics = (; concentration_evolution = ProportionalEvolution())

    for FT in (Float32, Float64)
        hⁿ, ℵⁿ, hᶜ, Δt = FT(1.5), FT(0.6), FT(0.05), FT(600)
        h(∂t_𝓋, hⁿ, ℵⁿ) = ice_volume_update(thermodynamics, ∂t_𝓋, hⁿ, ℵⁿ, hᶜ, Δt)[1]
        ℵ(∂t_𝓋, hⁿ, ℵⁿ) = ice_volume_update(thermodynamics, ∂t_𝓋, hⁿ, ℵⁿ, hᶜ, Δt)[2]
        V(∂t_𝓋, hⁿ, ℵⁿ) = prod(ice_volume_update(thermodynamics, ∂t_𝓋, hⁿ, ℵⁿ, hᶜ, Δt))
        derivatives(f, ∂t_𝓋, hⁿ, ℵⁿ) = autodiff(Reverse, f, Active, Active(∂t_𝓋), Active(hⁿ), Active(ℵⁿ))[1]

        # The state is returned unchanged
        @test h(zero(FT), hⁿ, ℵⁿ) === hⁿ
        @test ℵ(zero(FT), hⁿ, ℵⁿ) === ℵⁿ

        # The volume is differentiable at zero tendency; `h` and `ℵ` take the derivative of the freezing branch
        dℵ = Δt * (1 - ℵⁿ) / hᶜ
        @test all(derivatives(V, zero(FT), hⁿ, ℵⁿ) .≈ (Δt, ℵⁿ, hⁿ))
        @test all(derivatives(ℵ, zero(FT), hⁿ, ℵⁿ) .≈ (dℵ, 0, 1))
        @test all(derivatives(h, zero(FT), hⁿ, ℵⁿ) .≈ ((Δt - hⁿ * dℵ) / ℵⁿ, 1, 0))

        # No ice: finite derivatives in the reverse mode of compiled models, which takes `0 * NaN = 0`
        strong = set_strong_zero(Reverse)
        for (h₀, ℵ₀) in ((zero(FT), zero(FT)), (zero(FT), ℵⁿ), (hⁿ, zero(FT))), f in (h, ℵ)
            @test all(isfinite, autodiff(strong, f, Active, Active(zero(FT)), Active(h₀), Active(ℵ₀))[1])
        end
    end
end
