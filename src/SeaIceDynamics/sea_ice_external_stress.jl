using Adapt
using Oceananigans.BoundaryConditions: fill_halo_regions!
using Oceananigans.Fields: ZeroField, compute!, interior
using Oceananigans.Grids: halo_size, φnode, LatitudeLongitudeGrid, OrthogonalSphericalShellGrid
using Oceananigans.ImmersedBoundaries: ImmersedBoundaryGrid

# Default no-op implicit stress coefficients for stress types without
# an implicit component.
@inline implicit_τx_coefficient(i, j, k, grid, stress, clock, fields) = zero(grid)
@inline implicit_τy_coefficient(i, j, k, grid, stress, clock, fields) = zero(grid)

# Default no-op explicit stresses for stress types without
# an explicit component.
@inline explicit_τx(i, j, k, grid, stress, clock, fields) = zero(grid)
@inline explicit_τy(i, j, k, grid, stress, clock, fields) = zero(grid)

@inline explicit_τx(i, j, k, grid, stress::Number, clock, fields) = stress
@inline explicit_τy(i, j, k, grid, stress::Number, clock, fields) = stress

@inline explicit_τx(i, j, k, grid, stress::AbstractArray, clock, fields) =  @inbounds stress[i, j, k]
@inline explicit_τy(i, j, k, grid, stress::AbstractArray, clock, fields) =  @inbounds stress[i, j, k]

# NamedTuple stress (assuming it is `u` and `v`)
@inline implicit_τx_coefficient(i, j, k, grid, stress::NamedTuple, clock, fields) = implicit_τx_coefficient(i, j, k, grid, stress.u, clock, fields)
@inline implicit_τy_coefficient(i, j, k, grid, stress::NamedTuple, clock, fields) = implicit_τy_coefficient(i, j, k, grid, stress.v, clock, fields)

@inline explicit_τx(i, j, k, grid, stress::NamedTuple, clock, fields) = explicit_τx(i, j, k, grid, stress.u, clock, fields)
@inline explicit_τy(i, j, k, grid, stress::NamedTuple, clock, fields) = explicit_τy(i, j, k, grid, stress.v, clock, fields)

#####
##### Utility for computing the total stress
#####

@inline x_momentum_stress(i, j, k, grid, stress, clock, fields) =
    @inbounds explicit_τx(i, j, k, grid, stress, clock, fields) - implicit_τx_coefficient(i, j, k, grid, stress, clock, fields) * fields.u[i, j, k]

@inline y_momentum_stress(i, j, k, grid, stress, clock, fields) =
    @inbounds explicit_τy(i, j, k, grid, stress, clock, fields) - implicit_τy_coefficient(i, j, k, grid, stress, clock, fields) * fields.v[i, j, k]

#####
##### Stress materialization
#####

# Whether `field` already lives on `grid`, so it can be read across `grid`'s halo as-is.
@inline grids_match(field, grid) = field.grid === grid || (field.grid == grid && halo_size(field.grid) == halo_size(grid))

# By default a stress is left untouched (e.g. `nothing`, a `Number`, a `ZeroField`).
extended_external_variable(src, grid) = src

function extended_external_variable(src::Field, grid)
    grids_match(src, grid) && return src
    field = Field{Oceananigans.location(src)...}(grid; boundary_conditions = src.boundary_conditions, indices = src.indices)
    interior(field) .= interior(src)
    return field
end

# Refresh an extended external field from its source, then fill its halo.
function refresh_and_fill_external_field!(dst::Field, src)
    interior(dst) .= interior(src)
    fill_halo_regions!(dst)
    return nothing
end

refresh_and_fill_external_field!(::ZeroField, ::ZeroField) = nothing

materialize_stress(stress, grid) = extended_external_variable(stress, grid)

function materialize_stress(stress::NamedTuple, grid)
    u = extended_external_variable(stress.u, grid)
    v = extended_external_variable(stress.v, grid)
    return (; u, v)
end

# Compute the external stresses and fill their halos once per time step, before substepping.
update_external_stress!(stress, grid) = nothing

function update_external_stress!(stress::NamedTuple, grid)
    compute!(stress.u)
    compute!(stress.v)
    stress.u isa Field && fill_halo_regions!(stress.u)
    stress.v isa Field && fill_halo_regions!(stress.v)
    return nothing
end

#####
##### Ocean free surface
#####

# `η` is the ocean surface height extended onto `grid`; `η₀` is the source it is refreshed from.
function materialize_free_surface(η₀, gravitational_acceleration, grid)
    g = convert(eltype(grid), gravitational_acceleration)
    return (; η = extended_surface_height(η₀, grid), η₀, g)
end

extended_surface_height(η₀, grid) = η₀

extended_surface_height(::ZeroField, grid) = ZeroField(eltype(grid))

function extended_surface_height(η₀::Field, grid)
    Oceananigans.location(η₀) === (Center, Center, Nothing) && grids_match(η₀, grid) && return η₀
    η = Field{Center, Center, Nothing}(grid)
    interior(η) .= interior(η₀)
    fill_halo_regions!(η)
    return η
end

function update_free_surface!(free_surface)
    η, η₀ = free_surface
    compute!(η₀)
    η === η₀ || refresh_and_fill_external_field!(η, η₀)
    return nothing
end

#####
##### SemiImplicitStress
#####

struct SemiImplicitStress{U, V, US, VS, FT}
    uₑ  :: U   # external x-velocity read by the kernel (an extended copy after materialization)
    vₑ  :: V   # external y-velocity read by the kernel
    uₑ₀ :: US  # source x-velocity (e.g. live ocean-surface field); copied into uₑ each time step
    vₑ₀ :: VS  # source y-velocity
    ρₑ  :: FT
    Cᴰ  :: FT
    θ   :: FT
end

"""
    SemiImplicitStress(FT = Oceananigans.defaults.FloatType;
                       uₑ = ZeroField(FT),
                       vₑ = ZeroField(FT),
                       ρₑ = 1026.0,
                       Cᴰ = 5.5e-3,
                       θ = 0)

A structure representing the semi-implicit stress between the sea ice and an external fluid
(either the ocean or the atmosphere), calculated as:

```math
\\begin{align*}
τᵤ & = ρₑ Cᴰ \\sqrt{(uₑ - uᵢⁿ)² + (vₑ - vᵢⁿ)²} \\left[(uₑ - uᵢⁿ⁺¹) \\cos θ - (vₑ - vᵢⁿ) \\sin θ\\right] \\\\
τᵥ & = ρₑ Cᴰ \\sqrt{(uₑ - uᵢⁿ)² + (vₑ - vᵢⁿ)²} \\left[(vₑ - vᵢⁿ⁺¹) \\cos θ + (uₑ - uᵢⁿ) \\sin θ\\right]
\\end{align*}
```

where ``uₑ`` and ``vₑ`` are the external velocities, ``uᵢⁿ`` and ``vᵢⁿ`` are the sea ice velocities
at the current time step, ``uᵢⁿ⁺¹`` and ``vᵢⁿ⁺¹`` are the sea ice velocities at the next time step,
and ``θ`` is a turning angle that rotates the drag counterclockwise. The turning angle represents the
veering across an unresolved boundary layer, for example when ``uₑ`` is a geostrophic ocean current below
the Ekman layer. On `LatitudeLongitudeGrid` and `OrthogonalSphericalShellGrid`, ``θ`` is multiplied by the
sign of the local latitude, so that a positive ``θ`` turns the drag counterclockwise in the Northern Hemisphere
and clockwise in the Southern Hemisphere. On other grids ``θ`` is applied as given.

Arguments
==========
- `FT`: The field type of the velocities (optional, default: Oceananigans.defaults.FloatType).

Keyword Arguments
==================
- `uₑ`: The external x-velocity field.
- `vₑ`: The external y-velocity field.
- `ρₑ`: The density of the external fluid.
- `Cᴰ`: The drag coefficient.
- `θ`: The turning angle in radians. Default: `0`.
"""
function SemiImplicitStress(FT = Oceananigans.defaults.FloatType;
                            uₑ = ZeroField(FT),
                            vₑ = ZeroField(FT),
                            ρₑ = 1026.0,
                            Cᴰ = 5.5e-3,
                            θ = 0)
    return SemiImplicitStress(uₑ, vₑ, uₑ, vₑ, convert(FT, ρₑ), convert(FT, Cᴰ), convert(FT, θ))
end

function materialize_stress(τ::SemiImplicitStress, grid)
    # Extended copies of the external velocities, refreshed from the original source each time step.
    uₑ = extended_external_variable(τ.uₑ₀, grid)
    vₑ = extended_external_variable(τ.vₑ₀, grid)
    return SemiImplicitStress(uₑ, vₑ, τ.uₑ₀, τ.vₑ₀, τ.ρₑ, τ.Cᴰ, τ.θ)
end

# drop source velocities on the device.
Adapt.adapt_structure(to, τ::SemiImplicitStress) =
    SemiImplicitStress(Adapt.adapt(to, τ.uₑ),
                       Adapt.adapt(to, τ.vₑ),
                       nothing,
                       nothing,
                       τ.ρₑ,
                       τ.Cᴰ,
                       τ.θ)

function update_external_stress!(τ::SemiImplicitStress, grid)
    compute!(τ.uₑ₀)
    compute!(τ.vₑ₀)
    τ.uₑ === τ.uₑ₀ || refresh_and_fill_external_field!(τ.uₑ, τ.uₑ₀)
    τ.vₑ === τ.vₑ₀ || refresh_and_fill_external_field!(τ.vₑ, τ.vₑ₀)
    return nothing
end

function Base.show(io::IO, τ::SemiImplicitStress)
    print(io, "SemiImplicitStress", '\n')
    print(io, "├── uₑ: ", summary(τ.uₑ), '\n')
    print(io, "├── vₑ: ", summary(τ.vₑ), '\n')
    print(io, "├── ρₑ: ", τ.ρₑ, '\n')
    print(io, "├── Cᴰ: ", τ.Cᴰ, '\n')
    print(io, "└── θ: ", τ.θ)
end

const SphericalGrid = Union{LatitudeLongitudeGrid, OrthogonalSphericalShellGrid}

@inline hemisphere_sign(i, j, k, grid, ℓx, ℓy) = one(grid)
@inline hemisphere_sign(i, j, k, grid::SphericalGrid, ℓx, ℓy) = sign(φnode(i, j, k, grid, ℓx, ℓy, Center()))
@inline hemisphere_sign(i, j, k, grid::ImmersedBoundaryGrid, ℓx, ℓy) = hemisphere_sign(i, j, k, grid.underlying_grid, ℓx, ℓy)

@inline turning_angle(i, j, k, grid, τ::SemiImplicitStress, ℓx, ℓy) = τ.θ * hemisphere_sign(i, j, k, grid, ℓx, ℓy)

@inline function x_momentum_stress(i, j, k, grid, τ::SemiImplicitStress, clock, fields)
    uₑ = @inbounds τ.uₑ[i, j, k]
    Δu = @inbounds uₑ - fields.u[i, j, k]
    Δv = ℑxyᶠᶜᵃ(i, j, k, grid, τ.vₑ) - ℑxyᶠᶜᵃ(i, j, k, grid, fields.v)
    θ  = turning_angle(i, j, k, grid, τ, Face(), Center())
    return τ.ρₑ * τ.Cᴰ * sqrt(Δu^2 + Δv^2) * (Δu * cos(θ) - Δv * sin(θ))
end

@inline function y_momentum_stress(i, j, k, grid, τ::SemiImplicitStress, clock, fields)
    vₑ = @inbounds τ.vₑ[i, j, k]
    Δv = @inbounds vₑ - fields.v[i, j, k]
    Δu = ℑxyᶜᶠᵃ(i, j, k, grid, τ.uₑ) - ℑxyᶜᶠᵃ(i, j, k, grid, fields.u)
    θ  = turning_angle(i, j, k, grid, τ, Center(), Face())
    return τ.ρₑ * τ.Cᴰ * sqrt(Δu^2 + Δv^2) * (Δv * cos(θ) + Δu * sin(θ))
end

@inline function explicit_τx(i, j, k, grid, τ::SemiImplicitStress, clock, fields)
    uₑ = @inbounds τ.uₑ[i, j, k]
    Δu = @inbounds uₑ - fields.u[i, j, k]
    Δv = ℑxyᶠᶜᵃ(i, j, k, grid, τ.vₑ) - ℑxyᶠᶜᵃ(i, j, k, grid, fields.v)
    θ  = turning_angle(i, j, k, grid, τ, Face(), Center())
    return τ.ρₑ * τ.Cᴰ * sqrt(Δu^2 + Δv^2) * (uₑ * cos(θ) - Δv * sin(θ))
end

@inline function explicit_τy(i, j, k, grid, τ::SemiImplicitStress, clock, fields)
    vₑ = @inbounds τ.vₑ[i, j, k]
    Δv = @inbounds vₑ - fields.v[i, j, k]
    Δu = ℑxyᶜᶠᵃ(i, j, k, grid, τ.uₑ) - ℑxyᶜᶠᵃ(i, j, k, grid, fields.u)
    θ  = turning_angle(i, j, k, grid, τ, Center(), Face())
    return τ.ρₑ * τ.Cᴰ * sqrt(Δu^2 + Δv^2) * (vₑ * cos(θ) + Δu * sin(θ))
end

# Computed on the fly from the current velocities so that, inside the alternating substep,
# v's drag sees the just-updated u (and vice versa). The turning angle's cross term is explicit.
@inline function implicit_τx_coefficient(i, j, k, grid, τ::SemiImplicitStress, clock, fields)
    Δu = @inbounds τ.uₑ[i, j, k] - fields.u[i, j, k]
    Δv = ℑxyᶠᶜᵃ(i, j, k, grid, τ.vₑ) - ℑxyᶠᶜᵃ(i, j, k, grid, fields.v)
    θ  = turning_angle(i, j, k, grid, τ, Face(), Center())
    return τ.ρₑ * τ.Cᴰ * sqrt(Δu^2 + Δv^2) * cos(θ)
end

@inline function implicit_τy_coefficient(i, j, k, grid, τ::SemiImplicitStress, clock, fields)
    Δu = ℑxyᶜᶠᵃ(i, j, k, grid, τ.uₑ) - ℑxyᶜᶠᵃ(i, j, k, grid, fields.u)
    Δv = @inbounds τ.vₑ[i, j, k] - fields.v[i, j, k]
    θ  = turning_angle(i, j, k, grid, τ, Center(), Face())
    return τ.ρₑ * τ.Cᴰ * sqrt(Δu^2 + Δv^2) * cos(θ)
end
