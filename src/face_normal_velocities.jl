#####
##### Face-normal velocities on grids that evolve line means
#####
##### On a cubed sphere with a `volume_flux_operator` the prognostic velocities `u`, `v` are the components of the
##### velocity along the lines between cell centers, averaged over those lines. Near the cube vertices these differ
##### from the velocities normal to the faces, which transport needs. Oceananigans versions
##### without the operator keep `u`, `v` as the normal velocities.
#####

# Storage for the face-normal velocities, or `nothing` where `u` and `v` are already normal to the faces
normal_velocity_fields(grid) = nothing

# Compute the face-normal velocities from `velocities`, whose halos must be filled
compute_normal_velocities!(::Nothing, velocities) = nothing

@static if isdefined(Oceananigans.MultiRegion, :compute_face_normal_velocities!)
    function normal_velocity_fields(grid::Oceananigans.MultiRegion.MultiRegionGrids)
        return normal_velocity_fields(grid, Oceananigans.MultiRegion.volume_flux_operator(grid))
    end

    normal_velocity_fields(grid, ::Nothing) = nothing
    normal_velocity_fields(grid, operator) = (u = Field{Face, Center, Nothing}(grid), v = Field{Center, Face, Nothing}(grid))

    function compute_normal_velocities!(normal_velocities::NamedTuple, velocities)
        Oceananigans.MultiRegion.compute_face_normal_velocities!(normal_velocities.u, normal_velocities.v,
                                                                 velocities.u, velocities.v)
        return nothing
    end
end
