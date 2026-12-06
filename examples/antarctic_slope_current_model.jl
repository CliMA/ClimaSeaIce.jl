# # The Antarctic Slope Current
#
# This example couples an Oceananigans ocean to ClimaSeaIce sea ice in a coarse version of the
# Antarctic Slope Current configuration of [Si2022](@citet). A reentrant channel runs
# along an idealized Antarctic continental slope. Easterly winds blow over a full sea-ice cover, the
# ice drags the ocean beneath it, and the ocean returns that stress to the ice. Sea ice enters
# through a sponge at the southern, coastal boundary, and ocean temperature and salinity are
# restored to Antarctic profiles in sponges at both boundaries.
#
# [Si2022](@citet) resolve eddies with 1 km grid spacing and run for years. Here we use 8 km and one
# month, enough for the wind-driven slope current and the coupled ice–ocean stress balance to
# form and for the slope current to begin to meander, but not for a field of eddies or for tides.
#
# ## Install dependencies
#
# ```julia
# using Pkg
# pkg"add Oceananigans, ClimaSeaIce, CairoMakie"
# ```

using Oceananigans
using Oceananigans.Units
using Oceananigans.Operators: ℑxᶠᵃᵃ, ℑyᵃᶠᵃ, ℑxyᶠᶜᵃ, ℑxyᶜᶠᵃ
using ClimaSeaIce
using ClimaSeaIce.SeaIceThermodynamics: LinearLiquidus, melting_temperature
using Printf
using CairoMakie

arch = CPU()

# ## Domain and bathymetry
#
# The channel is periodic in the along-slope direction ``x`` and bounded at the coast (``y = 0``) and
# offshore (``y = L_y``). A 500 m deep continental shelf drops to the 4000 m deep ocean across a
# hyperbolic-tangent slope centred 150 km offshore. Four 300 m deep, 50 km wide troughs cut across
# the shelf and fade out on the slope; their walls let the sea floor exert a form stress on the flow.

Lx = 400kilometers
Ly = 450kilometers
H = 4000           # m, deep-ocean depth
shelf_depth = 500  # m
slope_center = 150kilometers
slope_width = 50kilometers

trough_number = 4
trough_depth = 300 # m
trough_width = 50kilometers

trough_centers = [Lx * (2n - 1) / 2trough_number for n in 1:trough_number]
across_trough(x) = sum(exp(-((x - xₙ) / (trough_width / 2))^4) for xₙ in trough_centers)
along_trough(y) = y < slope_center - slope_width ? 1.0 :
                  y < slope_center ? cos(π / 2 * (y - slope_center + slope_width) / slope_width)^2 : 0.0

trough(x, y) = trough_depth * across_trough(x) * along_trough(y)
slope_step(y) = (1 + tanh((y - slope_center) / slope_width)) / 2
sea_floor(x, y) = - (shelf_depth + trough(x, y)) - (H - shelf_depth - trough(x, y)) * slope_step(y)

# The vertical grid is finest at the surface and coarsest at depth, with 7 of its 20 levels on the shelf.

Nx, Ny, Nz = 50, 56, 20
z_faces(k) = - H * ((Nz + 1 - k) / Nz)^2

underlying_grid = RectilinearGrid(arch;
                                  size = (Nx, Ny, Nz),
                                  x = (0, Lx),
                                  y = (0, Ly),
                                  z = z_faces,
                                  halo = (7, 7, 7),
                                  topology = (Periodic, Bounded, Bounded))

grid = ImmersedBoundaryGrid(underlying_grid, GridFittedBottom(sea_floor))

# ## Parameters
#
# Drag coefficients, the Coriolis parameter, and sea-ice properties follow Table 1 of [Si2022](@citet).

ρₒ = 1026.0       # kg m⁻³, ocean reference density
ρₐ = 1.3          # kg m⁻³, air density
cₚ = 3991.0       # J kg⁻¹ K⁻¹, ocean heat capacity
Cᵢₒ = 5.54e-3     # ice–ocean drag coefficient
Cₐᵢ = 2e-3        # air–ice drag coefficient
Cₐₒ = 1e-3        # air–ocean drag coefficient
coriolis = FPlane(latitude = -63)

ice_salinity = 6.0  # psu
latent_heat = 334e3 # J kg⁻¹

# ## Atmosphere
#
# The wind blows westward and northward, with a speed that decreases linearly offshore. The
# atmosphere is otherwise chosen to exchange no heat with the ice, so the ice thickness is set by the
# inflow at the coast rather than by thermodynamics.

Uₐ(y) = - 6 * (1 - y / Ly) # m s⁻¹
Vₐ(y) = + 6 * (1 - y / Ly) # m s⁻¹
wind_speed(y) = sqrt(Uₐ(y)^2 + Vₐ(y)^2)

# ClimaSeaIce takes the top stress as the momentum flux out of the ice, which is minus the stress
# the wind exerts on it.

τₐᵢᵘ = Field{Face, Center, Nothing}(grid)
τₐᵢᵛ = Field{Center, Face, Nothing}(grid)
set!(τₐᵢᵘ, (x, y) -> - ρₐ * Cₐᵢ * wind_speed(y) * Uₐ(y))
set!(τₐᵢᵛ, (x, y) -> - ρₐ * Cₐᵢ * wind_speed(y) * Vₐ(y))
Oceananigans.BoundaryConditions.fill_halo_regions!((τₐᵢᵘ, τₐᵢᵛ))

# ## Ice–ocean fluxes
#
# The ocean surface feels the wind through open water and the ice through the ice cover. The heat
# flux from the ocean into the ice base is proportional to the departure of the surface temperature
# from the freezing point; it melts ice when the ocean is warmer than freezing and grows ice when the
# ocean is supercooled. Melting freshens the ocean and freezing rejects brine. The freezing point
# comes from ClimaSeaIce's linear liquidus, evaluated at the sea surface.

const liquidus = LinearLiquidus()
@inline freezing_temperature(S) = melting_temperature(liquidus, S)

@inline function ice_ocean_heat_flux(i, j, k, grid, T, S, uᵢ, vᵢ, u, v)
    Nz = size(grid, 3)
    Δu = ℑxᶠᵃᵃ(i, j, 1, grid, uᵢ) - ℑxᶠᵃᵃ(i, j, Nz, grid, u)
    Δv = ℑyᵃᶠᵃ(i, j, 1, grid, vᵢ) - ℑyᵃᶠᵃ(i, j, Nz, grid, v)
    u★ = sqrt(Cᵢₒ * (Δu^2 + Δv^2)) + 1e-3
    @inbounds Tₒ = T[i, j, Nz]
    @inbounds Sₒ = S[i, j, Nz]
    return ρₒ * cₚ * 0.006 * u★ * (Tₒ - freezing_temperature(Sₒ))
end

@inline function ocean_u_flux(i, j, k, grid, ℵ, uᵢ, vᵢ, u, v, τₐ)
    Nz = size(grid, 3)
    @inbounds Δu = uᵢ[i, j, 1] - u[i, j, Nz]
    Δv = ℑxyᶠᶜᵃ(i, j, 1, grid, vᵢ) - ℑxyᶠᶜᵃ(i, j, Nz, grid, v)
    τᵢₒ = ρₒ * Cᵢₒ * sqrt(Δu^2 + Δv^2) * Δu
    @inbounds τₐₒ = - Cₐₒ / Cₐᵢ * τₐ[i, j, 1]
    a = ℑxᶠᵃᵃ(i, j, 1, grid, ℵ)
    return - (a * τᵢₒ + (1 - a) * τₐₒ) / ρₒ
end

@inline function ocean_v_flux(i, j, k, grid, ℵ, uᵢ, vᵢ, u, v, τₐ)
    Nz = size(grid, 3)
    Δu = ℑxyᶜᶠᵃ(i, j, 1, grid, uᵢ) - ℑxyᶜᶠᵃ(i, j, Nz, grid, u)
    @inbounds Δv = vᵢ[i, j, 1] - v[i, j, Nz]
    τᵢₒ = ρₒ * Cᵢₒ * sqrt(Δu^2 + Δv^2) * Δv
    @inbounds τₐₒ = - Cₐₒ / Cₐᵢ * τₐ[i, j, 1]
    a = ℑyᵃᶠᵃ(i, j, 1, grid, ℵ)
    return - (a * τᵢₒ + (1 - a) * τₐₒ) / ρₒ
end

@inline ocean_T_flux(i, j, k, grid, ℵ, Q) = @inbounds ℵ[i, j, 1] * Q[i, j, 1] / (ρₒ * cₚ)
@inline ocean_S_flux(i, j, k, grid, ℵ, Q, S) = @inbounds ℵ[i, j, 1] * (S[i, j, size(grid, 3)] - ice_salinity) * Q[i, j, 1] / (ρₒ * latent_heat)

# The fluxes live in two-dimensional fields that the ocean boundary conditions and the ice model read.
# We create them now and connect them to the models once both exist.

Q  = Field{Center, Center, Nothing}(grid)
Jᵘ = Field{Face,   Center, Nothing}(grid)
Jᵛ = Field{Center, Face,   Nothing}(grid)
Jᵀ = Field{Center, Center, Nothing}(grid)
Jˢ = Field{Center, Center, Nothing}(grid)

# ## Sponges
#
# Two 20 km-wide sponges restore the ocean to boundary profiles, with a rate that grows linearly
# toward each boundary. Offshore, cold fresh surface water lies over warm salty deep water; on the
# shelf, the water is at the freezing point and uniformly fresh. The front between the two sits
# over the slope.

sponge_width = 20kilometers
southern_sponge(y) = max(0, 1 - y / sponge_width)
northern_sponge(y) = max(0, 1 - (Ly - y) / sponge_width)
sponge_mask(x, y, z) = southern_sponge(y) + northern_sponge(y)

transition(z) = (1 + tanh((- z - 400) / 150)) / 2
T_north(z) = - 1.8 + 2.3 * transition(z)
S_north(z) = 34.2 + 0.5 * transition(z)
S_south = 34.1
T_south = freezing_temperature(S_south)

T_front(y, z) = T_south + (T_north(z) - T_south) * slope_step(y)
S_front(y, z) = S_south + (S_north(z) - S_south) * slope_step(y)

T_target(x, y, z, t) = T_front(y, z)
S_target(x, y, z, t) = S_front(y, z)

restoring_rate = 1 / 12hours
forcing = (T = Relaxation(rate = restoring_rate, mask = sponge_mask, target = T_target),
           S = Relaxation(rate = restoring_rate, mask = sponge_mask, target = S_target),
           u = Relaxation(rate = restoring_rate, mask = sponge_mask),
           v = Relaxation(rate = restoring_rate, mask = sponge_mask))

# ## The ocean
#
# The ocean is hydrostatic with a free surface, WENO advection, and CATKE vertical mixing. Its surface
# fluxes come from the flux fields above; at the sea floor it feels quadratic drag.

bottom_drag = BulkDrag(coefficient = 2e-3)

boundary_conditions = (u = FieldBoundaryConditions(top = FluxBoundaryCondition(Jᵘ), bottom = bottom_drag, immersed = bottom_drag),
                       v = FieldBoundaryConditions(top = FluxBoundaryCondition(Jᵛ), bottom = bottom_drag, immersed = bottom_drag),
                       T = FieldBoundaryConditions(top = FluxBoundaryCondition(Jᵀ)),
                       S = FieldBoundaryConditions(top = FluxBoundaryCondition(Jˢ)))

equation_of_state = LinearEquationOfState(thermal_expansion = 3e-5, haline_contraction = 7.8e-4)

ocean = HydrostaticFreeSurfaceModel(grid;
                                    coriolis,
                                    forcing,
                                    boundary_conditions,
                                    buoyancy = SeawaterBuoyancy(; equation_of_state),
                                    tracers = (:T, :S),
                                    momentum_advection = WENO(order = 5),
                                    tracer_advection = WENO(order = 5),
                                    closure = CATKEVerticalDiffusivity(),
                                    free_surface = SplitExplicitFreeSurface(grid; substeps = 30))

# [Si2022](@citet) start from the offshore profile and spin up for years. We start with the front already
# over the slope, so the slope current can form within the month we run.

set!(ocean, T = (x, y, z) -> T_front(y, z), S = (x, y, z) -> S_front(y, z))

# ## The sea ice
#
# The ice has elasto-visco-plastic rheology. It feels the wind on top and the ocean surface velocity
# below, through a drag that is implicit in the ice velocity.

dynamics = SeaIceMomentumEquation(grid;
                                  coriolis,
                                  top_momentum_stress = (u = τₐᵢᵘ, v = τₐᵢᵛ),
                                  bottom_momentum_stress = SemiImplicitStress(uₑ = ocean.velocities.u,
                                                                              vₑ = ocean.velocities.v,
                                                                              ρₑ = ρₒ, Cᴰ = Cᵢₒ),
                                  rheology = ElastoViscoPlasticRheology(),
                                  solver = SplitExplicitSolver(grid; substeps = 120))

sea_ice = SeaIceModel(grid;
                      dynamics,
                      ice_salinity,
                      top_heat_flux = 0,
                      bottom_heat_flux = Q,
                      advection = WENO(order = 5),
                      timestepper = :ForwardEuler)

set!(sea_ice, h = 1, ℵ = 1)

# Now that both models exist, we define the flux computations.

T, S = ocean.tracers.T, ocean.tracers.S
u, v, _ = ocean.velocities
uᵢ, vᵢ = sea_ice.velocities
ℵ = sea_ice.ice_concentration

Q_operation  = KernelFunctionOperation{Center, Center, Nothing}(ice_ocean_heat_flux, grid, T, S, uᵢ, vᵢ, u, v)
Jᵘ_operation = KernelFunctionOperation{Face,   Center, Nothing}(ocean_u_flux, grid, ℵ, uᵢ, vᵢ, u, v, τₐᵢᵘ)
Jᵛ_operation = KernelFunctionOperation{Center, Face,   Nothing}(ocean_v_flux, grid, ℵ, uᵢ, vᵢ, u, v, τₐᵢᵛ)
Jᵀ_operation = KernelFunctionOperation{Center, Center, Nothing}(ocean_T_flux, grid, ℵ, Q)
Jˢ_operation = KernelFunctionOperation{Center, Center, Nothing}(ocean_S_flux, grid, ℵ, Q, S)

function compute_fluxes!()
    set!(Q, Q_operation)
    set!(Jᵘ, Jᵘ_operation)
    set!(Jᵛ, Jᵛ_operation)
    set!(Jᵀ, Jᵀ_operation)
    set!(Jˢ, Jˢ_operation)
    return nothing
end

# Ice enters through the southern sponge, where thickness and concentration relax to 1 m and full
# cover. Closer to the coast, the ice velocity is also nudged toward the free-drift inflow used by
# [Si2022](@citet): ``-0.14`` m s⁻¹ along the slope and ``0.11`` m s⁻¹ offshore. The compact ice
# resists the nudge, so the ice actually drifts offshore much more slowly than this. The velocity
# sponge is half as wide as the thickness sponge, so the ice it pushes offshore converges where
# thickness is still restored, rather than piling up just beyond the sponge. The northern sponge
# relaxes thickness and concentration too, removing the ice that converges there.

ice_velocity_sponge(y) = max(0, 1 - y / (sponge_width / 2))

ice_sponge_mask = Field{Center, Center, Nothing}(grid)
uᵢ_sponge_mask  = Field{Face,   Center, Nothing}(grid)
vᵢ_sponge_mask  = Field{Center, Face,   Nothing}(grid)
set!(ice_sponge_mask, (x, y) -> southern_sponge(y) + northern_sponge(y))
set!(uᵢ_sponge_mask, (x, y) -> ice_velocity_sponge(y))
set!(vᵢ_sponge_mask, (x, y) -> ice_velocity_sponge(y))

ice_restoring_rate = 1 / 2hours

function relax_sea_ice!(Δt)
    r = min(1, Δt * ice_restoring_rate)
    h = sea_ice.ice_thickness
    interior(h) .+= r .* interior(ice_sponge_mask) .* (1 .- interior(h))
    interior(ℵ) .+= r .* interior(ice_sponge_mask) .* (1 .- interior(ℵ))
    interior(uᵢ) .+= r .* interior(uᵢ_sponge_mask) .* (-0.14 .- interior(uᵢ))
    interior(vᵢ) .+= r .* interior(vᵢ_sponge_mask) .* (0.11 .- interior(vᵢ))
    return nothing
end

# ## Coupled time stepping
#
# We step the ocean with a `Simulation` and advance the sea ice in a callback after each ocean step,
# using the fluxes computed from the current state of both.

Δt = 5minutes
simulation = Simulation(ocean; Δt, stop_time = 30days)

function step_sea_ice!(sim)
    compute_fluxes!()
    time_step!(sea_ice, sim.Δt)
    relax_sea_ice!(sim.Δt)
    return nothing
end

simulation.callbacks[:sea_ice] = Callback(step_sea_ice!, IterationInterval(1))

wall_time = Ref(time_ns())

function progress(sim)
    elapsed = 1e-9 * (time_ns() - wall_time[])
    msg = @sprintf("time: %s, iteration: %d, max|u|: %.2f m s⁻¹, max|uᵢ|: %.2f m s⁻¹, wall time: %s",
                   prettytime(sim), iteration(sim), maximum(abs, u), maximum(abs, uᵢ), prettytime(elapsed))
    @info msg
    wall_time[] = time_ns()
    return nothing
end

add_callback!(simulation, progress, TimeInterval(5days))

# We save the ocean surface, the sea ice, and zonal means of the ocean and the ice. The surface
# speed is computed at cell centres from the two velocity components.

speed = Field(@at((Center, Center, Center), sqrt(u^2 + v^2)), indices = (:, :, Nz))

surface_outputs = (; u = view(u, :, :, Nz), s = speed, T = view(T, :, :, Nz), S = view(S, :, :, Nz),
                     h = sea_ice.ice_thickness, ℵ, uᵢ, vᵢ)

simulation.output_writers[:surface] = JLD2Writer(ocean, surface_outputs;
                                                 filename = "antarctic_slope_current_surface.jld2",
                                                 schedule = TimeInterval(1day),
                                                 overwrite_files = true)

zonal_mean_outputs = (; u = Average(u, dims = 1), T = Average(T, dims = 1), uᵢ = Average(uᵢ, dims = 1))

simulation.output_writers[:zonal_mean] = JLD2Writer(ocean, zonal_mean_outputs;
                                                    filename = "antarctic_slope_current_zonal_mean.jld2",
                                                    schedule = TimeInterval(1day),
                                                    overwrite_files = true)

run!(simulation)

# ## The slope current
#
# The top row shows the sea-ice thickness and the ocean surface speed. The bottom row shows
# the zonal-mean zonal velocity of the ocean, with isotherms and the sea floor between troughs (solid)
# and along a trough (dashed), and the zonal-mean zonal velocity of the ice and of the ocean surface.

s_surface = FieldTimeSeries("antarctic_slope_current_surface.jld2", "s")
h_surface = FieldTimeSeries("antarctic_slope_current_surface.jld2", "h")
u_mean = FieldTimeSeries("antarctic_slope_current_zonal_mean.jld2", "u")
T_mean = FieldTimeSeries("antarctic_slope_current_zonal_mean.jld2", "T")
uᵢ_mean = FieldTimeSeries("antarctic_slope_current_zonal_mean.jld2", "uᵢ")

times = s_surface.times
Nt = length(times)

# Oceananigans' Makie extension plots fields directly, takes their coordinates from the grid, and
# masks cells inside the sea floor. Coordinates are in metres, so we label the axes in kilometres.

km(values) = [string(round(Int, v / 1e3)) for v in values]

set_theme!(Theme(fontsize = 16))
fig = Figure(size = (1200, 900))

n = Observable(Nt)
title = @lift @sprintf("t = %s", prettytime(times[$n]))
fig[0, :] = Label(fig, title, fontsize = 20, tellwidth = false)

axh = Axis(fig[1, 1], xlabel = "x (km)", ylabel = "y (km)", xtickformat = km, ytickformat = km,
           title = "Sea-ice thickness (m)", aspect = DataAspect())
axs_surface = Axis(fig[1, 3], xlabel = "x (km)", ylabel = "y (km)", xtickformat = km, ytickformat = km,
                   title = "Ocean surface speed (m s⁻¹)", aspect = DataAspect())
axs = Axis(fig[2, 1], xlabel = "y (km)", ylabel = "z (m)", xtickformat = km,
           title = "Zonal-mean zonal velocity (m s⁻¹)")
axm = Axis(fig[2, 3], xlabel = "Zonal velocity (m s⁻¹)", ylabel = "y (km)", ytickformat = km,
           title = "Zonal mean at the surface")

hₙ = @lift h_surface[$n]
sₙ = @lift s_surface[$n]
ūₙ = @lift u_mean[$n]
T̄ₙ = @lift T_mean[$n]
ū_surfaceₙ = @lift view(u_mean[$n], 1, :, Nz)
ūᵢₙ = @lift uᵢ_mean[$n]

hm = heatmap!(axh, hₙ, colormap = :ice, colorrange = (0.95, 1.01))
Colorbar(fig[1, 2], hm)

hm = heatmap!(axs_surface, sₙ, colormap = :speed, colorrange = (0, 0.5))
Colorbar(fig[1, 4], hm)

umax = 0.3

y = ynodes(grid, Center())
hm = heatmap!(axs, ūₙ, colormap = :balance, colorrange = (-umax, umax), nan_color = :gray)
contour!(axs, T̄ₙ, levels = -1.8:0.3:0.6, color = :black, linewidth = 1)
lines!(axs, y, sea_floor.(0, y), color = :black, linewidth = 2)
lines!(axs, y, sea_floor.(trough_centers[1], y), color = :black, linewidth = 2, linestyle = :dash)
ylims!(axs, -H, 0)
Colorbar(fig[2, 2], hm)

lines!(axm, ūᵢₙ, label = "sea ice")
lines!(axm, ū_surfaceₙ, label = "ocean surface", linestyle = :dash)
axislegend(axm, position = :rb)

save("antarctic_slope_current.png", fig)
nothing # hide

# ![](antarctic_slope_current.png)

# And an animation of the whole run:

CairoMakie.record(fig, "antarctic_slope_current.mp4", 1:Nt, framerate = 8) do nn
    n[] = nn
end
nothing # hide

# ![](antarctic_slope_current.mp4)
