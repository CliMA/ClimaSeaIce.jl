using Adapt: Adapt
using Oceananigans.Grids: halo_size
using Oceananigans.ImmersedBoundaries: immersed_cell
using Oceananigans.Operators: Azᶜᶜᶜ, Δxᶜᶜᶜ, Δyᶜᶜᶜ, Δxᶠᶜᶜ, Δyᶠᶜᶜ, Δxᶜᶠᶜ, Δyᶜᶠᶜ, ℑxᶠᵃᵃ, ℑyᵃᶠᵃ
using Oceananigans.Utils: KernelParameters

"""
    struct IncrementalRemapping

Two-dimensional conservative transport of the ice concentration `ℵ` and of the thickness-like tracers
`h` and `hs`, following [Lipscomb and Hunke (2004)](@cite LipscombHunke2004).

`ℵ`, `h` and `hs` are reconstructed as limited linear functions inside each cell. The material crossing
a face during a step occupies the region swept by the backward trajectories of the face, and both the
transported area `𝔉_ℵ = ∫_R ℵ̃ dA` and the transported content `𝔉_𝓋 = ∫_R ℵ̃ h̃ dA` are integrals of the
same reconstruction over that same region, which keeps `h = 𝓋/ℵ` inside the range of `h̃` at any `ℵ`.
The integrals are evaluated by tensor Gauss--Legendre quadrature over the bilinear parametrization of
the swept region.

The transport integrates over the whole step, so the scheme requires `timestepper = :ForwardEuler`, a
Courant number below one in each direction, and a halo of at least two.

Keyword arguments
=================

- `quadrature_nodes`: number of Gauss--Legendre nodes per parametric direction. Default: `3`.
"""
struct IncrementalRemapping{N, R, T}
    reconstruction :: R
    transports :: T
end

IncrementalRemapping(; quadrature_nodes::Int = 3) = IncrementalRemapping{quadrature_nodes, Nothing, Nothing}(nothing, nothing)

Base.summary(::IncrementalRemapping{N}) where N = string("IncrementalRemapping(quadrature_nodes=", N, ")")
Base.show(io::IO, scheme::IncrementalRemapping) = print(io, summary(scheme))

Oceananigans.Grids.required_halo_size_x(::IncrementalRemapping) = 2
Oceananigans.Grids.required_halo_size_y(::IncrementalRemapping) = 2

function Adapt.adapt_structure(to, scheme::IncrementalRemapping{N}) where N
    reconstruction = Adapt.adapt(to, scheme.reconstruction)
    transports = Adapt.adapt(to, scheme.transports)
    return IncrementalRemapping{N, typeof(reconstruction), typeof(transports)}(reconstruction, transports)
end

function Oceananigans.Advection.materialize_advection(scheme::IncrementalRemapping{N, Nothing}, grid) where N
    Hx, Hy, _ = halo_size(grid)

    if Hx < 2 || Hy < 2
        throw(ArgumentError("IncrementalRemapping requires a horizontal halo of at least 2, got ($Hx, $Hy)"))
    end

    center_field() = Field{Center, Center, Nothing}(grid)

    # `(xa, ya)` is the centroid of the reconstructed ice area, which anchors the tracer reconstructions.
    reconstruction = (ℵx = center_field(), ℵy = center_field(),
                      hx = center_field(), hy = center_field(),
                      hsx = center_field(), hsy = center_field(),
                      xa = center_field(), ya = center_field())

    transports = (x = (ℵ = Field{Face, Center, Nothing}(grid),
                       𝓋 = Field{Face, Center, Nothing}(grid),
                       𝓋s = Field{Face, Center, Nothing}(grid)),
                  y = (ℵ = Field{Center, Face, Nothing}(grid),
                       𝓋 = Field{Center, Face, Nothing}(grid),
                       𝓋s = Field{Center, Face, Nothing}(grid)))

    R = typeof(reconstruction)
    T = typeof(transports)

    return IncrementalRemapping{N, R, T}(reconstruction, transports)
end

function validate_advection_timestepper(::IncrementalRemapping, timestepper)
    throw(ArgumentError("IncrementalRemapping requires timestepper = :ForwardEuler, got $(summary(timestepper))"))
end

validate_advection_timestepper(::IncrementalRemapping, ::ForwardEulerTimeStepper) = nothing

@inline minimum_ice_concentration(FT, ::IncrementalRemapping) = zero(FT)

#####
##### Gauss--Legendre rules on the unit interval
#####

@inline quadrature_rule(FT, ::Val{1}) = ((FT(1/2), FT(1)),)

@inline quadrature_rule(FT, ::Val{2}) = ((FT(1/2) - FT(0.28867513459481287), FT(1/2)),
                                         (FT(1/2) + FT(0.28867513459481287), FT(1/2)))

@inline quadrature_rule(FT, ::Val{3}) = ((FT(1/2) - FT(0.3872983346207417), FT(5/18)),
                                         (FT(1/2),                          FT(8/18)),
                                         (FT(1/2) + FT(0.3872983346207417), FT(5/18)))

@inline quadrature_rule(FT, ::Val{4}) = ((FT(1/2) - FT(0.43056815579702629), FT(0.17392742256872693)),
                                         (FT(1/2) - FT(0.16999052179242816), FT(0.32607257743127307)),
                                         (FT(1/2) + FT(0.16999052179242816), FT(0.32607257743127307)),
                                         (FT(1/2) + FT(0.43056815579702629), FT(0.17392742256872693)))

#####
##### Limited linear reconstruction
#####

@inline submerged(i, j, k, grid) = false
@inline submerged(i, j, k, ibg::ImmersedBoundaryGrid) = immersed_cell(i, j, k, ibg)

@inline wet_value(i, j, k, grid, c, c₀) = @inbounds ifelse(submerged(i, j, k, grid), c₀, c[i, j, k])

@inline function neighborhood_extrema(i, j, k, grid, c)
    @inbounds c₀ = c[i, j, k]

    cᵂ  = wet_value(i-1, j,   k, grid, c, c₀)
    cᴱ  = wet_value(i+1, j,   k, grid, c, c₀)
    cˢ  = wet_value(i,   j-1, k, grid, c, c₀)
    cᴺ  = wet_value(i,   j+1, k, grid, c, c₀)
    cˢᵂ = wet_value(i-1, j-1, k, grid, c, c₀)
    cˢᴱ = wet_value(i+1, j-1, k, grid, c, c₀)
    cᴺᵂ = wet_value(i-1, j+1, k, grid, c, c₀)
    cᴺᴱ = wet_value(i+1, j+1, k, grid, c, c₀)

    cmin = min(c₀, cᵂ, cᴱ, cˢ, cᴺ, cˢᵂ, cˢᴱ, cᴺᵂ, cᴺᴱ)
    cmax = max(c₀, cᵂ, cᴱ, cˢ, cᴺ, cˢᵂ, cˢᴱ, cᴺᴱ, cᴺᵂ)
    return cmin, cmax
end

# Thickness of a neighbor, replaced by the local value where that neighbor carries no ice, so open
# water does not drag the thickness reconstruction of an ice-covered cell toward zero.
@inline function iced_thickness(i, j, k, grid, h, ℵ, h₀)
    @inbounds ℵᵢ = ℵ[i, j, k]
    @inbounds hᵢ = h[i, j, k]
    ℵᵐⁱⁿ = minimum_ice_concentration(typeof(h₀))
    iced = (ℵᵢ > ℵᵐⁱⁿ) & !submerged(i, j, k, grid)
    return ifelse(iced, hᵢ, h₀)
end

@inline function iced_extrema(i, j, k, grid, h, ℵ, h₀)
    hᵂ  = iced_thickness(i-1, j,   k, grid, h, ℵ, h₀)
    hᴱ  = iced_thickness(i+1, j,   k, grid, h, ℵ, h₀)
    hˢ  = iced_thickness(i,   j-1, k, grid, h, ℵ, h₀)
    hᴺ  = iced_thickness(i,   j+1, k, grid, h, ℵ, h₀)
    hˢᵂ = iced_thickness(i-1, j-1, k, grid, h, ℵ, h₀)
    hˢᴱ = iced_thickness(i+1, j-1, k, grid, h, ℵ, h₀)
    hᴺᵂ = iced_thickness(i-1, j+1, k, grid, h, ℵ, h₀)
    hᴺᴱ = iced_thickness(i+1, j+1, k, grid, h, ℵ, h₀)

    hmin = min(h₀, hᵂ, hᴱ, hˢ, hᴺ, hˢᵂ, hˢᴱ, hᴺᵂ, hᴺᴱ)
    hmax = max(h₀, hᵂ, hᴱ, hˢ, hᴺ, hˢᵂ, hˢᴱ, hᴺᵂ, hᴺᴱ)
    return hmin, hmax
end

# Barth--Jespersen scaling: the largest α ≤ 1 keeping the reconstruction within the neighborhood
# bounds over a cell whose extreme corner sits `δ` away from the anchor.
@inline function limiting_factor(δ, c₀, cmin, cmax)
    α = min(one(δ), (cmax - c₀) / δ, (c₀ - cmin) / δ)
    return ifelse(δ > 0, α, one(δ))
end

@inline function centered_x_gradient(i, j, k, grid, c)
    @inbounds c₀ = c[i, j, k]
    δc = wet_value(i+1, j, k, grid, c, c₀) - wet_value(i-1, j, k, grid, c, c₀)
    return δc / (Δxᶠᶜᶜ(i, j, k, grid) + Δxᶠᶜᶜ(i+1, j, k, grid))
end

@inline function centered_y_gradient(i, j, k, grid, c)
    @inbounds c₀ = c[i, j, k]
    δc = wet_value(i, j+1, k, grid, c, c₀) - wet_value(i, j-1, k, grid, c, c₀)
    return δc / (Δyᶜᶠᶜ(i, j, k, grid) + Δyᶜᶠᶜ(i, j+1, k, grid))
end

@inline function iced_x_gradient(i, j, k, grid, h, ℵ, h₀)
    δh = iced_thickness(i+1, j, k, grid, h, ℵ, h₀) - iced_thickness(i-1, j, k, grid, h, ℵ, h₀)
    return δh / (Δxᶠᶜᶜ(i, j, k, grid) + Δxᶠᶜᶜ(i+1, j, k, grid))
end

@inline function iced_y_gradient(i, j, k, grid, h, ℵ, h₀)
    δh = iced_thickness(i, j+1, k, grid, h, ℵ, h₀) - iced_thickness(i, j-1, k, grid, h, ℵ, h₀)
    return δh / (Δyᶜᶠᶜ(i, j, k, grid) + Δyᶜᶠᶜ(i, j+1, k, grid))
end

# Anchoring at the area centroid `(xa, ya)` makes the area-weighted mean of the reconstruction return
# the cell mean exactly.
@inline function limited_tracer_gradients(i, j, k, grid, h, ℵ, xa, ya, Δx, Δy)
    @inbounds h₀ = h[i, j, k]

    hx = iced_x_gradient(i, j, k, grid, h, ℵ, h₀)
    hy = iced_y_gradient(i, j, k, grid, h, ℵ, h₀)

    hmin, hmax = iced_extrema(i, j, k, grid, h, ℵ, h₀)

    δh = abs(hx) * (Δx / 2 + abs(xa)) + abs(hy) * (Δy / 2 + abs(ya))
    α = limiting_factor(δh, h₀, hmin, hmax)

    return α * hx, α * hy
end

@inline limited_tracer_gradients(i, j, k, grid, ::Nothing, ℵ, xa, ya, Δx, Δy) = zero(grid), zero(grid)

@kernel function _compute_remapping_reconstruction!(reconstruction, grid, ℵ, h, hs)
    i, j = @index(Global, NTuple)
    k = size(grid, 3)

    Δx = Δxᶜᶜᶜ(i, j, k, grid)
    Δy = Δyᶜᶜᶜ(i, j, k, grid)

    @inbounds ℵ₀ = ℵ[i, j, k]

    ℵx = centered_x_gradient(i, j, k, grid, ℵ)
    ℵy = centered_y_gradient(i, j, k, grid, ℵ)

    ℵmin, ℵmax = neighborhood_extrema(i, j, k, grid, ℵ)

    δℵ = abs(ℵx) * Δx / 2 + abs(ℵy) * Δy / 2
    α = limiting_factor(δℵ, ℵ₀, ℵmin, ℵmax)

    α = ifelse(submerged(i, j, k, grid), zero(α), α)

    ℵx = α * ℵx
    ℵy = α * ℵy

    # xa = ∫ℵ̃ x dA / ∫ℵ̃ dA = ℵx Δx² / (12 ℵ₀), measured from the cell center, and likewise in y
    ℵᵐⁱⁿ = minimum_ice_concentration(typeof(ℵ₀))
    iced = ℵ₀ > ℵᵐⁱⁿ
    xa = ifelse(iced, ℵx * Δx^2 / (12 * ℵ₀), zero(ℵ₀))
    ya = ifelse(iced, ℵy * Δy^2 / (12 * ℵ₀), zero(ℵ₀))

    hx, hy = limited_tracer_gradients(i, j, k, grid, h, ℵ, xa, ya, Δx, Δy)
    hsx, hsy = limited_tracer_gradients(i, j, k, grid, hs, ℵ, xa, ya, Δx, Δy)

    @inbounds begin
        reconstruction.ℵx[i, j, 1] = ℵx
        reconstruction.ℵy[i, j, 1] = ℵy
        reconstruction.hx[i, j, 1] = hx
        reconstruction.hy[i, j, 1] = hy
        reconstruction.hsx[i, j, 1] = hsx
        reconstruction.hsy[i, j, 1] = hsy
        reconstruction.xa[i, j, 1] = xa
        reconstruction.ya[i, j, 1] = ya
    end
end

#####
##### Point evaluation of the reconstruction
#####

# Evaluate the reconstructions at `(x, y)`, measured from the center of cell `(i, j)`. The point may lie in a
# neighboring cell, whose own reconstruction is then used. The neighbors are read at constant offsets and the
# values selected, so that the indices do not depend on the velocity: an array compiler turns an index that does
# into a gather, and on several devices into a copy of the whole field.
@inline function cell_reconstruction(i, j, k, ℵ, h, hs, r)
    ice = @inbounds (ℵ[i, j, k], r.ℵx[i, j, 1], r.ℵy[i, j, 1], r.xa[i, j, 1], r.ya[i, j, 1])
    return ice, tracer_reconstruction(i, j, k, h, r.hx, r.hy), tracer_reconstruction(i, j, k, hs, r.hsx, r.hsy)
end

@inline tracer_reconstruction(i, j, k, ::Nothing, hx, hy) = nothing
@inline tracer_reconstruction(i, j, k, h, hx, hy) = @inbounds (h[i, j, k], hx[i, j, 1], hy[i, j, 1])

@inline select_value(condition, a, b) = ifelse(condition, a, b)
@inline select_value(condition, ::Nothing, ::Nothing) = nothing
@inline select_value(condition, a::Tuple, b::Tuple) = map((aₙ, bₙ) -> select_value(condition, aₙ, bₙ), a, b)

@inline select_neighbor(d, (a⁻, a⁰, a⁺)::NTuple{3, Any}) = select_value(d == -1, a⁻, select_value(d == 1, a⁺, a⁰))

# The swept region of an x-face reaches the cells on either side of it, `i-1` and `i`, and their neighbors in y.
@inline x_face_cells(i, j, k, ℵ, h, hs, r) =
    (map(j′ -> cell_reconstruction(i-1, j′, k, ℵ, h, hs, r), (j-1, j, j+1)),
     map(j′ -> cell_reconstruction(i,   j′, k, ℵ, h, hs, r), (j-1, j, j+1)))

@inline y_face_cells(i, j, k, ℵ, h, hs, r) =
    (map(i′ -> cell_reconstruction(i′, j-1, k, ℵ, h, hs, r), (i-1, i, i+1)),
     map(i′ -> cell_reconstruction(i′, j,   k, ℵ, h, hs, r), (i-1, i, i+1)))

@inline function reconstruct_at_x_face(i, j, k, grid, x, y, (west, east))
    Δx = Δxᶜᶜᶜ(i, j, k, grid)
    in_west = x < -Δx/2
    dj, yc = y_neighbor(i, j, k, grid, y)
    xc = ifelse(in_west, -Δxᶠᶜᶜ(i, j, k, grid), zero(grid))
    cell = select_neighbor(dj, select_value(in_west, west, east))
    return reconstruct(x - xc, y - yc, cell)
end

@inline function reconstruct_at_y_face(i, j, k, grid, x, y, (south, north))
    Δy = Δyᶜᶜᶜ(i, j, k, grid)
    in_south = y < -Δy/2
    di, xc = x_neighbor(i, j, k, grid, x)
    yc = ifelse(in_south, -Δyᶜᶠᶜ(i, j, k, grid), zero(grid))
    cell = select_neighbor(di, select_value(in_south, south, north))
    return reconstruct(x - xc, y - yc, cell)
end

# Offset of the cell that contains `x`, and the position of its center
@inline function x_neighbor(i, j, k, grid, x)
    Δx = Δxᶜᶜᶜ(i, j, k, grid)
    di = ifelse(x < -Δx/2, -1, ifelse(x > Δx/2, 1, 0))
    xc = ifelse(di == -1, -Δxᶠᶜᶜ(i, j, k, grid), ifelse(di == 1, Δxᶠᶜᶜ(i+1, j, k, grid), zero(grid)))
    return di, xc
end

@inline function y_neighbor(i, j, k, grid, y)
    Δy = Δyᶜᶜᶜ(i, j, k, grid)
    dj = ifelse(y < -Δy/2, -1, ifelse(y > Δy/2, 1, 0))
    yc = ifelse(dj == -1, -Δyᶜᶠᶜ(i, j, k, grid), ifelse(dj == 1, Δyᶜᶠᶜ(i, j+1, k, grid), zero(grid)))
    return dj, yc
end

@inline function reconstruct(δx, δy, ((ℵ, ℵx, ℵy, xa, ya), h, hs))
    ℵ̃ = ℵ + ℵx * δx + ℵy * δy
    δxa = δx - xa
    δya = δy - ya
    return max(ℵ̃, zero(ℵ̃)), reconstruct_tracer(h, δxa, δya), reconstruct_tracer(hs, δxa, δya)
end

@inline reconstruct_tracer(::Nothing, δx, δy) = zero(δx)
@inline reconstruct_tracer((h, hx, hy), δx, δy) = h + hx * δx + hy * δy

#####
##### Transport through the swept region of a face
#####

# Sum over the nodes of the tensor quadrature of N × N points of `f(p, wp, q, wq)`, which returns a tuple of three
@inline function quadrature_sum(f::F, FT, ::Val{N}) where {F, N}
    rule = quadrature_rule(FT, Val(N))

    @inline function node(n)
        m, l = fldmod1(n, N)
        @inbounds p, wp = rule[m]
        @inbounds q, wq = rule[l]
        return f(p, wp, q, wq)
    end

    return reduce((a, b) -> map(+, a, b), ntuple(node, Val(N^2)); init = (zero(FT), zero(FT), zero(FT)))
end

# Swept region: (x, y)(η, s) = p(η) - s Δt 𝐮(η) on [0, 1]², with `p` along the face and `𝐮` the interpolated corner
# velocity, local to the face midpoint. The signed Jacobian subtracts the two lobes of a sign-changing face.
@inline function x_face_transport(i, j, k, grid, nodes, Δt, u, v, ℵ, h, hs, r)
    Δy = Δyᶠᶜᶜ(i, j, k, grid)
    xᶜ = Δxᶜᶜᶜ(i, j, k, grid) / 2

    u₁ = ℑyᵃᶠᵃ(i, j,   k, grid, u)
    v₁ = ℑxᶠᵃᵃ(i, j,   k, grid, v)
    u₂ = ℑyᵃᶠᵃ(i, j+1, k, grid, u)
    v₂ = ℑxᶠᵃᵃ(i, j+1, k, grid, v)

    δu = u₂ - u₁
    δv = v₂ - v₁

    cells = x_face_cells(i, j, k, ℵ, h, hs, r)

    return quadrature_sum(eltype(grid), nodes) do η, wη, s, ws
        uη = u₁ + η * δu
        vη = v₁ + η * δv

        x = - s * Δt * uη
        y = - Δy/2 + η * Δy - s * Δt * vη

        𝒥 = Δt * uη * Δy + s * Δt^2 * (δu * vη - uη * δv)

        ℵ̃, h̃, h̃s = reconstruct_at_x_face(i, j, k, grid, x - xᶜ, y, cells)

        w = wη * ws * 𝒥
        (w * ℵ̃, w * ℵ̃ * h̃, w * ℵ̃ * h̃s)
    end
end

@inline function y_face_transport(i, j, k, grid, nodes, Δt, u, v, ℵ, h, hs, r)
    Δx = Δxᶜᶠᶜ(i, j, k, grid)
    yᶜ = Δyᶜᶜᶜ(i, j, k, grid) / 2

    u₁ = ℑyᵃᶠᵃ(i,   j, k, grid, u)
    v₁ = ℑxᶠᵃᵃ(i,   j, k, grid, v)
    u₂ = ℑyᵃᶠᵃ(i+1, j, k, grid, u)
    v₂ = ℑxᶠᵃᵃ(i+1, j, k, grid, v)

    δu = u₂ - u₁
    δv = v₂ - v₁

    cells = y_face_cells(i, j, k, ℵ, h, hs, r)

    return quadrature_sum(eltype(grid), nodes) do ξ, wξ, s, ws
        uξ = u₁ + ξ * δu
        vξ = v₁ + ξ * δv

        x = - Δx/2 + ξ * Δx - s * Δt * uξ
        y = - s * Δt * vξ

        𝒥 = Δt * vξ * Δx + s * Δt^2 * (δv * uξ - vξ * δu)

        ℵ̃, h̃, h̃s = reconstruct_at_y_face(i, j, k, grid, x, y - yᶜ, cells)

        w = wξ * ws * 𝒥
        (w * ℵ̃, w * ℵ̃ * h̃, w * ℵ̃ * h̃s)
    end
end

# Nothing crosses an immersed face.
@inline mask_immersed_transport_x(i, j, k, grid, 𝔉) = 𝔉
@inline mask_immersed_transport_y(i, j, k, grid, 𝔉) = 𝔉

@inline mask_immersed_transport_x(i, j, k, ibg::ImmersedBoundaryGrid, 𝔉) = conditional_flux_fcc(i, j, k, ibg, zero(ibg), 𝔉)

@inline mask_immersed_transport_y(i, j, k, ibg::ImmersedBoundaryGrid, 𝔉) = conditional_flux_cfc(i, j, k, ibg, zero(ibg), 𝔉)

@kernel function _compute_x_transports!(transports, grid, nodes, Δt, u, v, ℵ, h, hs, reconstruction)
    i, j = @index(Global, NTuple)
    k = size(grid, 3)

    𝔉ℵ, 𝔉𝓋, 𝔉𝓈 = x_face_transport(i, j, k, grid, nodes, Δt, u, v, ℵ, h, hs, reconstruction)

    𝔉ℵ = mask_immersed_transport_x(i, j, k, grid, 𝔉ℵ)
    𝔉𝓋 = mask_immersed_transport_x(i, j, k, grid, 𝔉𝓋)
    𝔉𝓈 = mask_immersed_transport_x(i, j, k, grid, 𝔉𝓈)

    @inbounds begin
        transports.ℵ[i, j, 1] = 𝔉ℵ
        transports.𝓋[i, j, 1] = 𝔉𝓋
        transports.𝓋s[i, j, 1] = 𝔉𝓈
    end
end

@kernel function _compute_y_transports!(transports, grid, nodes, Δt, u, v, ℵ, h, hs, reconstruction)
    i, j = @index(Global, NTuple)
    k = size(grid, 3)

    𝔉ℵ, 𝔉𝓋, 𝔉𝓈 = y_face_transport(i, j, k, grid, nodes, Δt, u, v, ℵ, h, hs, reconstruction)

    𝔉ℵ = mask_immersed_transport_y(i, j, k, grid, 𝔉ℵ)
    𝔉𝓋 = mask_immersed_transport_y(i, j, k, grid, 𝔉𝓋)
    𝔉𝓈 = mask_immersed_transport_y(i, j, k, grid, 𝔉𝓈)

    @inbounds begin
        transports.ℵ[i, j, 1] = 𝔉ℵ
        transports.𝓋[i, j, 1] = 𝔉𝓋
        transports.𝓋s[i, j, 1] = 𝔉𝓈
    end
end

#####
##### Tendencies
#####

@inline function transport_divergence(i, j, 𝔉x, 𝔉y)
    @inbounds return 𝔉x[i+1, j, 1] - 𝔉x[i, j, 1] + 𝔉y[i, j+1, 1] - 𝔉y[i, j, 1]
end

@kernel function _compute_remapping_tendencies!(Gⁿ, grid, transports, Δt, snow_thickness)
    i, j = @index(Global, NTuple)
    k = size(grid, 3)

    V = Azᶜᶜᶜ(i, j, k, grid) * Δt

    @inbounds begin
        Gⁿ.ℵ[i, j, 1] = - transport_divergence(i, j, transports.x.ℵ, transports.y.ℵ) / V
        Gⁿ.h[i, j, 1] = - transport_divergence(i, j, transports.x.𝓋, transports.y.𝓋) / V
    end

    compute_remapping_snow_tendency!(i, j, Gⁿ, transports, V, snow_thickness)
end

@inline compute_remapping_snow_tendency!(i, j, Gⁿ, transports, V, ::Nothing) = nothing

@inline function compute_remapping_snow_tendency!(i, j, Gⁿ, transports, V, snow_thickness)
    @inbounds Gⁿ.hs[i, j, 1] = - transport_divergence(i, j, transports.x.𝓋s, transports.y.𝓋s) / V
    return nothing
end

function compute_tracer_tendencies!(model::SIM, advection::IncrementalRemapping{N}, Δt) where N
    grid = model.grid
    arch = architecture(grid)

    Nx, Ny, _ = size(grid)

    ℵ = model.ice_concentration
    h = model.ice_thickness
    hs = model.snow_thickness

    u = model.velocities.u
    v = model.velocities.v

    reconstruction = advection.reconstruction
    transports = advection.transports

    # The transport through a boundary face reads the reconstruction of the cell outside it, so the
    # first halo cell is reconstructed too.
    reconstruction_parameters = KernelParameters(0:Nx+1, 0:Ny+1)
    launch!(arch, grid, reconstruction_parameters, _compute_remapping_reconstruction!, reconstruction, grid, ℵ, h, hs)

    nodes = Val(N)

    launch!(arch, grid, KernelParameters(1:Nx+1, 1:Ny), _compute_x_transports!, transports.x, grid, nodes, Δt, u, v, ℵ, h, hs, reconstruction)
    launch!(arch, grid, KernelParameters(1:Nx, 1:Ny+1), _compute_y_transports!, transports.y, grid, nodes, Δt, u, v, ℵ, h, hs, reconstruction)
    launch!(arch, grid, :xy, _compute_remapping_tendencies!, model.timestepper.Gⁿ, grid, transports, Δt, hs)

    return nothing
end
