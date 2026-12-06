# # Slab versus layered thermodynamics during a cold snap
#
# ClimaSeaIce has two vertical representations of sea-ice thermodynamics:
#
#   * `SlabThermodynamics`, a zero-layer model in which the ice stores no heat and the
#     temperature varies linearly from the surface to the base, and
#   * `ColumnEnergyThermodynamics`, a layered model that resolves the vertical temperature
#     profile with prognostic internal energy on a column grid.
#
# This example exposes both to the same sudden drop in surface temperature. The slab
# adjusts instantly: its conductive flux, and with it basal growth, jumps as soon as the
# surface cools. The layered column has to remove the heat stored in its interior first,
# so basal growth lags while the cold front diffuses down to the base.
#
# ## Install dependencies
#
# ```julia
# using Pkg
# pkg"add Oceananigans, ClimaSeaIce, CairoMakie"
# ```

using Oceananigans
using Oceananigans.Units
using ClimaSeaIce
using ClimaSeaIce.SeaIceThermodynamics
using CairoMakie

# ## Shared parameters
#
# Both models use fresh ice (zero salinity, so it melts at 0 °C), the same phase-transition
# parameters, the same conductivity, and the same initial thickness. The ice starts in
# equilibrium with a surface at -2 °C, and at ``t = 0`` the surface drops to -20 °C.
# The base stays at the melting temperature.

phase_transitions = PhaseTransitions(heat_capacity = 2100)
sea_ice_density = phase_transitions.density
conductivity = 2.0 # W m⁻¹ K⁻¹

melting_temperature = 0.0 # °C
initial_thickness = 1.0 # m
initial_surface_temperature = -2.0 # °C
surface_temperature = -20.0 # °C

# ## The zero-layer slab
#
# The slab grid is a single point.

slab_grid = RectilinearGrid(size = (), topology = (Flat, Flat, Flat))

slab_thermodynamics = SlabThermodynamics(slab_grid;
                                         internal_heat_flux = ConductiveFlux(; conductivity),
                                         top_heat_boundary_condition = PrescribedTemperature(surface_temperature))

slab = SeaIceModel(slab_grid; ice_thermodynamics = slab_thermodynamics, phase_transitions, sea_ice_density)
set!(slab, h = initial_thickness, ℵ = 1)

# ## The layered column
#
# The column has 20 layers. Its grid spans a reference height of 1, which the model
# stretches to the ice thickness. The base is held at the melting temperature with
# `IceWaterThermalEquilibrium`, so the conductive flux into the base freezes new ice there.

Nz = 20
column_grid = RectilinearGrid(size = Nz, z = SeaIceColumnDiscretization((0, 1)), topology = (Flat, Flat, Bounded))

column_thermodynamics = prescribed_salinity_enthalpy_thermodynamics(column_grid;
    relation = QuadraticLiquidusEnergyRelation(Float64; phase_transitions),
    salinity_profile = 0,
    energy_transport = ConductiveTemperatureTransport(; conductivity),
    heat_boundary_conditions = (top = PrescribedTemperature(surface_temperature),
                                bottom = IceWaterThermalEquilibrium(salinity = 0)))

column = SeaIceModel(column_grid; ice_thermodynamics = column_thermodynamics, phase_transitions, sea_ice_density)
set!(column, h = initial_thickness, ℵ = 1)

# The initial temperature is set on the reference column, where `z` is the normalized
# height above the base: the linear profile in equilibrium with the -2 °C surface.

set!(column_thermodynamics; bulk_salinity = 0, temperature = z -> initial_surface_temperature * z)

# ## Running both models
#
# We step both models for 10 days and record the thickness every hour, and the column
# temperature profile at a few times.

Δt = 10minutes
stop_time = 10days
Nt = round(Int, stop_time / Δt)

thickness(model) = first(interior(model.ice_thickness))
column_temperature() = vec(Array(interior(column_thermodynamics.fields.temperature, 1, 1, :)))

times = [0.0]
slab_thickness = [thickness(slab)]
column_thickness = [thickness(column)]

profile_times = [0, 6hours, 1day, 3days, 10days]
profiles = [(time = 0.0, h = thickness(column), T = column_temperature())]

for n in 1:Nt
    time_step!(slab, Δt)
    time_step!(column, Δt)
    t = n * Δt

    if n % round(Int, 1hour / Δt) == 0
        push!(times, t)
        push!(slab_thickness, thickness(slab))
        push!(column_thickness, thickness(column))
    end

    any(≈(t), profile_times) && push!(profiles, (time = t, h = thickness(column), T = column_temperature()))
end

# ## Growth rate, thickness, and temperature profiles
#
# The first two panels compare the basal growth rate and the thickness of the two models with
# the quasi-steady Stefan law that the slab follows,
#
# ```math
# h(t)^2 = h_0^2 + \frac{2 k \, (T_m - T_s)}{ρ L} t ,
# ```
#
# where ``k`` is the conductivity, ``T_m - T_s`` the temperature difference across the ice,
# ``ρ`` the ice density, and ``L`` the latent heat of fusion.
# The third panel shows the layered column's temperature profiles (solid) against the slab's
# linear profile for the same thickness (dashed).

L = phase_transitions.reference_latent_heat
stefan_thickness = @. sqrt(initial_thickness^2 + 2conductivity * (melting_temperature - surface_temperature) * times / (sea_ice_density * L))

set_theme!(Theme(fontsize = 18, linewidth = 3))
colors = Makie.wong_colors()

growth_rate(h) = diff(h) ./ diff(times) .* day
midpoint_times = (times[1:end-1] .+ times[2:end]) ./ 2

fig = Figure(size = (1500, 500))

axr = Axis(fig[1, 1], xlabel = "Time (days)", ylabel = "Growth rate (cm day⁻¹)", title = "Basal growth rate")
lines!(axr, midpoint_times ./ day, 1e2 .* growth_rate(slab_thickness), color = colors[1], label = "slab (zero-layer)")
lines!(axr, midpoint_times ./ day, 1e2 .* growth_rate(column_thickness), color = colors[2], label = "layered column")
lines!(axr, midpoint_times ./ day, 1e2 .* growth_rate(stefan_thickness), color = :black, linestyle = :dot, linewidth = 2, label = "Stefan law")
axislegend(axr, position = :rb)

axh = Axis(fig[1, 2], xlabel = "Time (days)", ylabel = "Ice thickness (cm)", title = "Ice thickness")
lines!(axh, times ./ day, 1e2 .* slab_thickness, color = colors[1], label = "slab (zero-layer)")
lines!(axh, times ./ day, 1e2 .* column_thickness, color = colors[2], label = "layered column")
lines!(axh, times ./ day, 1e2 .* stefan_thickness, color = :black, linestyle = :dot, linewidth = 2, label = "Stefan law")
axislegend(axh, position = :lt)

axT = Axis(fig[1, 3], xlabel = "Temperature (°C)", ylabel = "Depth (cm)", title = "Temperature profiles")

for (n, profile) in enumerate(profiles)
    h = profile.h
    depths = @. -h * (1 - ((1:Nz) - 1/2) / Nz)
    label = prettytime(profile.time)
    lines!(axT, profile.T, 1e2 .* depths, color = colors[n], label = label)
    profile.time > 0 && lines!(axT, [0, surface_temperature], [-1e2 * h, 0], color = colors[n], linestyle = :dash, linewidth = 2)
end

axislegend(axT, position = :lb)

save("slab_versus_layered_thermodynamics.png", fig)
nothing # hide

# ![](slab_versus_layered_thermodynamics.png)
#
# The slab's growth rate jumps as soon as the surface cools, and the slab then follows the
# Stefan law. The layered column keeps growing at its pre-cold-snap rate for about half a day,
# until the cold front diffusing down from the surface reaches the base; meanwhile its profiles
# bend away from the slab's linear one as the interior gives up its stored heat. The column's
# growth rate catches up over the next few days. It then grows at nearly the slab's rate,
# slightly slower because the ice it adds at the base must also be cooled, and stays behind by
# the ice it did not grow during the adjustment.
