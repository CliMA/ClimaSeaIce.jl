# # Column energy thermodynamics comparison
#
# This example compares two one-dimensional column configurations:
#
#   * a Bitz-Lipscomb-style fixed-salinity enthalpy column, constructed with
#     `prescribed_salinity_enthalpy_thermodynamics`;
#   * an evolving-salinity mushy column, constructed with
#     `evolving_salinity_mushy_thermodynamics`.
#
# Both columns start from the same temperature and bulk-salinity profiles and
# use the same surface cooling and basal ocean heat flux. The fixed-salinity
# column keeps bulk salinity prescribed, while the mushy column diffuses bulk
# salinity with closed salinity boundaries.
#
# ## Install dependencies
#
# ```julia
# using Pkg
# pkg"add Oceananigans, ClimaSeaIce, CairoMakie"
# ```

using Printf
using Oceananigans
using Oceananigans.Fields: interior, set!
using Oceananigans.Units
using ClimaSeaIce
using ClimaSeaIce.SeaIceThermodynamics
using CairoMakie

# ## Model configuration
#
# Each column is the vertical grid of a `SeaIceModel`. Fluxes follow the model convention shared with the slab:
# positive means heat leaving the ice, so a positive top flux cools the column (heat into the air) and a positive
# bottom flux warms it (ocean heat into the base). With flux boundaries on both faces the ice thickness does not
# change, and the columns keep a height of 1 m.

Nz = 32
unit_column_grid() = RectilinearGrid(size = Nz, z = SeaIceVerticalDiscretization((0, 1)), topology = (Flat, Flat, Bounded))

relation = QuadraticLiquidusEnergyRelation(Float64)

top_surface_flux = 15.0  # W m^-2, cooling at the top face (heat into the air)
bottom_ocean_flux = 2.0  # W m^-2, ocean heat input at the bottom face

heat_boundary_conditions = (top = FluxBoundary(), bottom = FluxBoundary())
energy_transport = ConductiveTemperatureTransport(conductivity = 2.0)

# The initial salinity increases toward the surface. The mushy configuration
# smooths this profile with a deliberately visible closed-boundary diffusivity.

initial_temperature(ζ) = -4 - 10ζ
initial_salinity(ζ) = 4 + 3ζ

bitz_lipscomb = prescribed_salinity_enthalpy_thermodynamics(unit_column_grid();
    relation,
    salinity_profile = initial_salinity,
    energy_transport,
    heat_boundary_conditions)

mushy = evolving_salinity_mushy_thermodynamics(unit_column_grid();
    relation,
    energy_transport,
    salinity_transport = BulkSalinityDiffusion(diffusivity = 2e-7),
    heat_boundary_conditions)

function fixed_thickness_model(thermodynamics)
    model = SeaIceModel(thermodynamics.fields.internal_energy.grid; ice_thermodynamics = thermodynamics,
                        top_heat_flux = top_surface_flux, bottom_heat_flux = bottom_ocean_flux)
    set!(model, h = 1, ℵ = 1)
    return model
end

# Functions passed to `set!` are evaluated at the normalized height above the ice base, ``ζ ∈ [0, 1]``.

set!(bitz_lipscomb; T = initial_temperature, bulk_salinity = initial_salinity)
set!(mushy; T = initial_temperature, bulk_salinity = initial_salinity)

bitz_lipscomb_model = fixed_thickness_model(bitz_lipscomb)
mushy_model = fixed_thickness_model(mushy)

# ## Running the columns
#
# We run both columns for twelve days and store temperature and salinity
# profiles every six hours for plotting and animation.

Δt = 1hour
stop_time = 12days
save_interval = 6hours

column_values(field) = vec(Array(interior(field, 1, 1, :)))
column_integral(field) = sum(column_values(field)) / Nz

column_profiles() = (times = Float64[], temperature = Vector{Float64}[], salinity = Vector{Float64}[])

function save_profiles!(simulation, profiles)
    thermodynamics = simulation.model.ice_thermodynamics
    push!(profiles.times, time(simulation))
    push!(profiles.temperature, column_values(thermodynamics.fields.temperature))
    push!(profiles.salinity, column_values(thermodynamics.fields.bulk_salinity))
    return nothing
end

bitz_lipscomb_profiles = column_profiles()
mushy_profiles = column_profiles()

initial_bitz_lipscomb_energy = column_integral(bitz_lipscomb.fields.internal_energy)
initial_mushy_energy = column_integral(mushy.fields.internal_energy)
initial_mushy_salt = column_integral(mushy.fields.bulk_salinity)

bitz_lipscomb_simulation = Simulation(bitz_lipscomb_model; Δt, stop_time)
mushy_simulation = Simulation(mushy_model; Δt, stop_time)

add_callback!(bitz_lipscomb_simulation, save_profiles!, TimeInterval(save_interval), parameters = bitz_lipscomb_profiles)
add_callback!(mushy_simulation, save_profiles!, TimeInterval(save_interval), parameters = mushy_profiles)

run!(bitz_lipscomb_simulation)
run!(mushy_simulation)

times = bitz_lipscomb_profiles.times

# ## Quantitative comparison
#
# With fixed thickness the column energy changes by the net boundary heat input, ``(Q_b - Q_u) t``, and the
# closed-boundary salinity diffusion conserves the column salt content.

expected_energy_change = stop_time * (bottom_ocean_flux - top_surface_flux)

final_bitz_lipscomb_temperature = last(bitz_lipscomb_profiles.temperature)
final_mushy_temperature = last(mushy_profiles.temperature)
final_bitz_lipscomb_salinity = last(bitz_lipscomb_profiles.salinity)
final_mushy_salinity = last(mushy_profiles.salinity)

comparison = (
    elapsed_days = stop_time / day,
    bitz_lipscomb_surface_temperature = final_bitz_lipscomb_temperature[end],
    mushy_surface_temperature = final_mushy_temperature[end],
    max_temperature_difference = maximum(abs.(final_bitz_lipscomb_temperature .- final_mushy_temperature)),
    max_salinity_difference = maximum(abs.(final_bitz_lipscomb_salinity .- final_mushy_salinity)),
    bitz_lipscomb_energy_error = column_integral(bitz_lipscomb.fields.internal_energy) - initial_bitz_lipscomb_energy - expected_energy_change,
    mushy_energy_error = column_integral(mushy.fields.internal_energy) - initial_mushy_energy - expected_energy_change,
    mushy_salt_error = column_integral(mushy.fields.bulk_salinity) - initial_mushy_salt,
)

println("Column comparison after ", comparison.elapsed_days, " days")
@printf("  BL surface temperature:    %.3f °C\n", comparison.bitz_lipscomb_surface_temperature)
@printf("  Mushy surface temperature: %.3f °C\n", comparison.mushy_surface_temperature)
@printf("  Max |T_BL - T_mushy|:      %.3e K\n", comparison.max_temperature_difference)
@printf("  Max |S_BL - S_mushy|:      %.3e psu\n", comparison.max_salinity_difference)
@printf("  BL energy error:           %.3e J m^-2\n", comparison.bitz_lipscomb_energy_error)
@printf("  Mushy energy error:        %.3e J m^-2\n", comparison.mushy_energy_error)
@printf("  Mushy salt error:          %.3e psu m\n", comparison.mushy_salt_error)

# ## Final profiles

z = collect(range(1 / (2Nz), 1 - 1 / (2Nz), length = Nz))

set_theme!(Theme(fontsize = 18, linewidth = 3))
colors = Makie.wong_colors()

fig = Figure(size = (1000, 620))

axT = Axis(fig[1, 1],
           xlabel = "Temperature (°C)",
           ylabel = "Height above ice base (m)",
           title = "Temperature after 12 days")

axS = Axis(fig[1, 2],
           xlabel = "Bulk salinity (psu)",
           ylabel = "Height above ice base (m)",
           title = "Bulk salinity after 12 days")

lines!(axT, first(bitz_lipscomb_profiles.temperature), z, color = (:gray30, 0.5), label = "initial")
lines!(axT, final_bitz_lipscomb_temperature, z, color = colors[1], label = "BL fixed salinity")
lines!(axT, final_mushy_temperature, z, color = colors[2], linestyle = :dash, label = "mushy evolving salinity")

lines!(axS, first(bitz_lipscomb_profiles.salinity), z, color = (:gray30, 0.5), label = "initial")
lines!(axS, final_bitz_lipscomb_salinity, z, color = colors[1], label = "BL fixed salinity")
lines!(axS, final_mushy_salinity, z, color = colors[2], linestyle = :dash, label = "mushy evolving salinity")

axislegend(axT, position = :lb)
axislegend(axS, position = :lb)

save("column_energy_comparison.png", fig)
nothing # hide

# ![](column_energy_comparison.png)

# ## Temperature animation
#
# The animation shows both temperature profiles throughout the run. The BL
# column remains tied to the fixed salinity profile, while the mushy column
# evolves as salinity diffusion changes the local energy-temperature relation.

animation = Figure(size = (760, 560))
ax = Axis(animation[1, 1],
          xlabel = "Temperature (°C)",
          ylabel = "Height above ice base (m)",
          title = "Column temperature evolution")

xlims!(ax, -19, -3)
ylims!(ax, 0, 1)

frame = Observable(1)
bitz_lipscomb_frame = @lift bitz_lipscomb_profiles.temperature[$frame]
mushy_frame = @lift mushy_profiles.temperature[$frame]
time_label = lift(frame) do n
    @sprintf("t = %.1f days", times[n] / day)
end

lines!(ax, bitz_lipscomb_frame, z, color = colors[1], label = "BL fixed salinity")
lines!(ax, mushy_frame, z, color = colors[2], linestyle = :dash, label = "mushy evolving salinity")
text!(ax, -18.5, 0.08, text = time_label, align = (:left, :bottom))
axislegend(ax, position = :lb)

CairoMakie.record(animation, "column_energy_temperature_evolution.mp4", eachindex(times);
                  framerate = 8) do n
    frame[] = n
end
nothing # hide

# ![](column_energy_temperature_evolution.mp4)

# ## Surface melting
#
# A `MeltingConstrainedFluxBalance` top holds the surface at the melting point of the top cell, and the heat that
# conduction does not carry into the column melts the ice. This column does not conduct, so all of the surface heat
# melts ice, and each layer is removed at the energy that melts it. Near its melting point this saline ice is mostly
# brine, so it melts much faster than fresh ice would.

melt_grid = RectilinearGrid(size = 4, z = SeaIceVerticalDiscretization((0, 1)), topology = (Flat, Flat, Bounded))

melt_salinity = 3.0
melt_initial_temperature = -0.2
requested_melt_flux = 1000.0 # W m^-2 into the surface
melt_time_step = 1hour
melt_stop_time = 2days

melt_column = prescribed_salinity_enthalpy_thermodynamics(melt_grid;
    relation,
    salinity_profile = melt_salinity,
    energy_transport = ConductiveTemperatureTransport(conductivity = 0.0),
    heat_boundary_conditions = (top = MeltingConstrainedFluxBalance(), bottom = FluxBoundary()))

# A warming surface flux (heat into the ice) is negative in the upward-positive convention.
melt_model = SeaIceModel(melt_grid; ice_thermodynamics = melt_column, sea_ice_density = 900,
                         top_heat_flux = -requested_melt_flux, bottom_heat_flux = 0)

set!(melt_model, h = 1, ℵ = 1)
set!(melt_column; bulk_salinity = melt_salinity, T = melt_initial_temperature)

melt_times = Float64[]
melt_thicknesses = Float64[]
melt_temperatures = Float64[]

function save_melt_state!(simulation)
    push!(melt_times, time(simulation))
    push!(melt_thicknesses, first(interior(melt_model.ice_thickness)))
    push!(melt_temperatures, last(column_values(melt_column.fields.temperature)))
    return nothing
end

melt_simulation = Simulation(melt_model; Δt = melt_time_step, stop_time = melt_stop_time)
add_callback!(melt_simulation, save_melt_state!, IterationInterval(1))
run!(melt_simulation)

println("Surface melting case after ", melt_stop_time / day, " days")
@printf("  Final thickness:            %.3f m\n", last(melt_thicknesses))
@printf("  Thickness lost:             %.3f m\n", first(melt_thicknesses) - last(melt_thicknesses))
@printf("  Final top-cell temperature: %.3f °C\n", last(melt_temperatures))

melt_fig = Figure(size = (980, 520))

axh = Axis(melt_fig[1, 1],
           xlabel = "Time (days)",
           ylabel = "Ice thickness (m)",
           title = "Surface melt from the surface balance")

axmT = Axis(melt_fig[2, 1],
            xlabel = "Time (days)",
            ylabel = "Top-cell temperature (°C)",
            title = "Without conduction the top cell keeps its temperature")

lines!(axh, melt_times ./ day, melt_thicknesses, color = colors[3])
lines!(axmT, melt_times ./ day, melt_temperatures, color = colors[5])

save("column_energy_surface_melt.png", melt_fig)
nothing # hide

# ![](column_energy_surface_melt.png)

# ## Resolved column versus slab under identical forcing
#
# The column thermodynamics reads its forcing from `model.external_heat_fluxes`, exactly like
# `SlabThermodynamics`, so the *same* flux set drives both. Here we place a resolved column and a
# zero-dimensional slab under an identical cooling surface flux and an ice–ocean equilibrium base, then compare
# how the ice thickness grows. Fluxes are upward-positive (shared with the slab), so the cooling surface flux is
# positive. The two stay close, with the resolved column lagging slightly because it stores internal energy that
# the quasi-steady slab does not.

comparison_top_flux = 30.0 # W m^-2, surface cooling
comparison_time_step = 1hour
comparison_stop_time = 60days
initial_comparison_thickness = 0.5

column_grid = RectilinearGrid(size = (1, 1, 16),
                              x = (0, 1), y = (0, 1),
                              z = SeaIceVerticalDiscretization((0, 3)),
                              topology = (Periodic, Periodic, Bounded))

column_thermodynamics = prescribed_salinity_enthalpy_thermodynamics(column_grid;
    relation,
    salinity_profile = 0.0,
    energy_transport = ConductiveTemperatureTransport(conductivity = 2.0),
    heat_boundary_conditions = (top = MeltingConstrainedFluxBalance(),
                                bottom = IceWaterThermalEquilibrium(salinity = 0)))

column_model = SeaIceModel(column_grid;
    ice_thermodynamics = column_thermodynamics,
    top_heat_flux = comparison_top_flux,
    bottom_heat_flux = 0)

set!(column_model, h = initial_comparison_thickness, ℵ = 1)
set!(column_thermodynamics; bulk_salinity = 0.0, T = -5.0)

slab_grid = RectilinearGrid(size = (1, 1, 1),
                            x = (0, 1), y = (0, 1),
                            z = (-3, 0),
                            topology = (Periodic, Periodic, Bounded))

slab_model = SeaIceModel(slab_grid;
    ice_thermodynamics = sea_ice_slab_thermodynamics(slab_grid),
    top_heat_flux = comparison_top_flux,
    bottom_heat_flux = 0)

set!(slab_model, h = initial_comparison_thickness, ℵ = 1)

thickness_history() = (times = Float64[], thickness = Float64[])

function save_thickness!(simulation, history)
    push!(history.times, time(simulation))
    push!(history.thickness, first(interior(simulation.model.ice_thickness)))
    return nothing
end

column_history = thickness_history()
slab_history = thickness_history()

column_simulation = Simulation(column_model; Δt = comparison_time_step, stop_time = comparison_stop_time)
slab_simulation = Simulation(slab_model; Δt = comparison_time_step, stop_time = comparison_stop_time)

add_callback!(column_simulation, save_thickness!, TimeInterval(1day), parameters = column_history)
add_callback!(slab_simulation, save_thickness!, TimeInterval(1day), parameters = slab_history)

run!(column_simulation)
run!(slab_simulation)

comparison_times = column_history.times
column_thickness = column_history.thickness
slab_thickness = slab_history.thickness

thickness_comparison = (
    elapsed_days = comparison_stop_time / day,
    final_column_thickness = last(column_thickness),
    final_slab_thickness = last(slab_thickness),
    max_thickness_difference = maximum(abs.(column_thickness .- slab_thickness)),
)

println("Resolved column vs slab after ", thickness_comparison.elapsed_days, " days of identical surface cooling")
@printf("  Column ice thickness:    %.3f m\n", thickness_comparison.final_column_thickness)
@printf("  Slab ice thickness:      %.3f m\n", thickness_comparison.final_slab_thickness)
@printf("  Max |h_column - h_slab|: %.3e m\n", thickness_comparison.max_thickness_difference)

slab_fig = Figure(size = (820, 520))
axc = Axis(slab_fig[1, 1],
           xlabel = "Time (days)",
           ylabel = "Ice thickness (m)",
           title = "Resolved column vs slab under identical surface cooling")

lines!(axc, comparison_times ./ day, column_thickness, color = colors[1], label = "resolved column")
lines!(axc, comparison_times ./ day, slab_thickness, color = colors[2], linestyle = :dash, label = "slab")
axislegend(axc, position = :rb)

save("column_vs_slab_thickness.png", slab_fig)
nothing # hide

# ![](column_vs_slab_thickness.png)
