using Oceananigans.Architectures: architecture
using Oceananigans.Fields: Field, Center, Face
using Oceananigans.Grids: Grids, AbstractVerticalCoordinate, AbstractUnderlyingGrid, Bounded, rnode, new_data
using Oceananigans.Operators: Operators
using Oceananigans.ImmersedBoundaries: ImmersedBoundaryGrid
using Oceananigans.Utils: launch!
using KernelAbstractions: @kernel, @index

"""
    SeaIceVerticalDiscretization(reference_faces)

Vertical coordinate for a sea-ice column whose surface and base interfaces move independently. The reference layers
partition `reference_faces = (rᵇ, rᵗ)`, and the height of the reference node `r` in column `(i, j)` is

    z(r) = zᵇⁿ + (r - rᵇ) / (rᵗ - rᵇ) * (zᵗⁿ - zᵇⁿ),

where `zᵗⁿ` and `zᵇⁿ` are the heights of the top and base interfaces of the column, whose thickness is `zᵗⁿ - zᵇⁿ`.
`zᵗ⁻` and `zᵇ⁻` hold the interfaces at the start of the step.
"""
struct SeaIceVerticalDiscretization{CF, CC, DF, DC, H} <: AbstractVerticalCoordinate
    cᵃᵃᶠ :: CF
    cᵃᵃᶜ :: CC
    Δᵃᵃᶠ :: DF
    Δᵃᵃᶜ :: DC
     zᵗⁿ :: H
     zᵇⁿ :: H
     zᵗ⁻ :: H
     zᵇ⁻ :: H
end

function SeaIceVerticalDiscretization(reference_faces)
    return SeaIceVerticalDiscretization(reference_faces, reference_faces, nothing, nothing, nothing, nothing, nothing, nothing)
end

function Grids.validate_dimension_specification(T, ξ::SeaIceVerticalDiscretization, dir, N, FT)
    cᵃᵃᶠ = Grids.validate_dimension_specification(T, ξ.cᵃᵃᶠ, dir, N, FT)
    cᵃᵃᶜ = Grids.validate_dimension_specification(T, ξ.cᵃᵃᶜ, dir, N, FT)
    return SeaIceVerticalDiscretization(cᵃᵃᶠ, cᵃᵃᶜ, ξ.Δᵃᵃᶠ, ξ.Δᵃᵃᶜ, ξ.zᵗⁿ, ξ.zᵇⁿ, ξ.zᵗ⁻, ξ.zᵇ⁻)
end

Adapt.@adapt_structure SeaIceVerticalDiscretization

function Grids.generate_coordinate(FT, topology, size, halo, coordinate::SeaIceVerticalDiscretization, coordinate_name, dim::Int, arch)
    dim == 3 && coordinate_name == :z || throw(ArgumentError("SeaIceVerticalDiscretization is supported only for the z-coordinate"))

    Nx, Ny, Nz = size
    Hx, Hy, Hz = halo
    reference_faces = coordinate.cᵃᵃᶠ

    Lr, rᵃᵃᶠ, rᵃᵃᶜ, Δrᵃᵃᶠ, Δrᵃᵃᶜ = Grids.generate_coordinate(FT, topology[3](), Nz, Hz, reference_faces, :r, arch)

    args = (FT, arch, (Center, Center, Nothing), topology, (Nx, Ny, Nz), (Hx, Hy, Hz))
    zᵗⁿ = new_data(args...)
    zᵇⁿ = new_data(args...)
    zᵗ⁻ = new_data(args...)
    zᵇ⁻ = new_data(args...)

    # A fresh grid is a resting column of the reference height: base at 0, surface at Lr.
    fill!(zᵇⁿ, zero(FT)); fill!(zᵇ⁻, zero(FT))
    fill!(zᵗⁿ, convert(FT, Lr)); fill!(zᵗ⁻, convert(FT, Lr))

    coordinate = SeaIceVerticalDiscretization(rᵃᵃᶠ, rᵃᵃᶜ, Δrᵃᵃᶠ, Δrᵃᵃᶜ, zᵗⁿ, zᵇⁿ, zᵗ⁻, zᵇ⁻)

    return Lr, coordinate
end

const SeaIceColumnUnderlyingGrid = AbstractUnderlyingGrid{<:Any, <:Any, <:Any, <:Bounded, <:SeaIceVerticalDiscretization}
const SeaIceColumnGrid = Union{SeaIceColumnUnderlyingGrid,
                               ImmersedBoundaryGrid{<:Any, <:Any, <:Any, <:Any, <:SeaIceColumnUnderlyingGrid}}

@inline sea_ice_discretization(grid::SeaIceColumnUnderlyingGrid) = grid.z
@inline sea_ice_discretization(grid::ImmersedBoundaryGrid) = grid.underlying_grid.z

@inline function column_height(grid, i, j)
    z = sea_ice_discretization(grid)
    return @inbounds z.zᵗⁿ[i, j, 1] - z.zᵇⁿ[i, j, 1]
end

@inline function previous_column_height(grid, i, j)
    z = sea_ice_discretization(grid)
    return @inbounds z.zᵗ⁻[i, j, 1] - z.zᵇ⁻[i, j, 1]
end

# z-star metric: σ = column height / reference height.
@inline Operators.σⁿ(i, j, k, grid::SeaIceColumnUnderlyingGrid, ℓx, ℓy, ℓz) = column_height(grid, i, j) / grid.Lz
@inline Operators.σ⁻(i, j, k, grid::SeaIceColumnUnderlyingGrid, ℓx, ℓy, ℓz) = previous_column_height(grid, i, j) / grid.Lz

@inline Operators.Δzᶜᶜᶜ(i, j, k, grid::SeaIceColumnGrid) = Operators.Δrᶜᶜᶜ(i, j, k, grid) * Operators.σⁿ(i, j, k, grid, Center(), Center(), Center())
@inline Operators.Δzᶜᶜᶠ(i, j, k, grid::SeaIceColumnGrid) = Operators.Δrᶜᶜᶠ(i, j, k, grid) * Operators.σⁿ(i, j, k, grid, Center(), Center(), Face())

@inline Grids.znode(i, j, k, grid::SeaIceColumnUnderlyingGrid, ::Center, ::Center, ℓz) = rnode(i, j, k, grid, Center(), Center(), ℓz) * Operators.σⁿ(i, j, k, grid, Center(), Center(), ℓz) + @inbounds grid.z.zᵇⁿ[i, j, 1]

# Columns at rest: surface at z = 0, base at z = -ice_thickness.
@kernel function _initialize_column_interfaces!(z, ice_thickness)
    i, j = @index(Global, NTuple)
    @inbounds begin
        h = ice_thickness[i, j, 1]
        z.zᵗⁿ[i, j, 1] = zero(h)
        z.zᵇⁿ[i, j, 1] = -h
        z.zᵗ⁻[i, j, 1] = zero(h)
        z.zᵇ⁻[i, j, 1] = -h
    end
end

function initialize_column_interfaces!(grid, ice_thickness)
    launch!(architecture(grid), grid, :xy, _initialize_column_interfaces!, sea_ice_discretization(grid), ice_thickness)
    return nothing
end
