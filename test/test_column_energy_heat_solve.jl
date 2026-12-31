using ClimaSeaIce.SeaIceThermodynamics:
    BulkSalinityDiffusion,
    BrinePocketConductivity,
    ConductiveTemperatureTransport,
    ExponentialShortwaveAbsorption,
    FixedDrainedIceSalinityProfile,
    FixedSalinityBrinePocketEnergyRelation,
    FluxBoundary,
    NoSalinityTransport,
    PrescribedTemperature,
    QuadraticLiquidusEnergyRelation,
    SeaIceVerticalDiscretization,
    assemble_column_energy_system!,
    column_energy_time_step!,
    column_salinity_time_step!,
    compute_column_shortwave_flux!,
    compute_column_thermodynamic_diagnostics!,
    compute_column_transport_coefficients!,
    evolving_salinity_mushy_thermodynamics,
    ice_thermal_conductivity,
    internal_energy,
    prescribed_salinity_enthalpy_thermodynamics,
    temperature

using Oceananigans
using Oceananigans.TimeSteppers: Clock
using Oceananigans.Fields: interior, set!, ConstantField
using Test

# Reference conservative remap of piecewise-constant layer averages; uncovered target intervals take `fill_value`.
function conservative_column_remap(source_values, source_faces, target_faces; fill_value = zero(eltype(source_values)))
    target_values = similar(source_values, length(target_faces) - 1)
    for k in eachindex(target_values)
        zᵇ, zᵗ = target_faces[k], target_faces[k+1]
        overlap_integral = zero(eltype(source_values))
        for s in eachindex(source_values)
            overlap = max(min(zᵗ, source_faces[s+1]) - max(zᵇ, source_faces[s]), 0)
            overlap_integral += (source_values[s] - fill_value) * overlap
        end
        target_values[k] = fill_value + overlap_integral / (zᵗ - zᵇ)
    end
    return target_values
end

@testset "Face conductivities are harmonic means of the layer conductivities" begin
    maykut = BrinePocketConductivity(Float64)

    grid = RectilinearGrid(size = 4, z = SeaIceVerticalDiscretization((0, 1)), topology = (Flat, Flat, Bounded))
    profile = FixedDrainedIceSalinityProfile(Float64)
    thermodynamics = prescribed_salinity_enthalpy_thermodynamics(grid;
        relation = FixedSalinityBrinePocketEnergyRelation(Float64),
        salinity_profile = profile,
        energy_transport = ConductiveTemperatureTransport(conductivity = maykut),
        heat_boundary_conditions = insulating_boundaries())

    set!(thermodynamics; bulk_salinity = profile, T = ζ -> -15 + 10ζ)
    compute_column_transport_coefficients!(thermodynamics)

    T = column_values(thermodynamics.fields.temperature)
    S = column_values(thermodynamics.fields.bulk_salinity)
    K = [ice_thermal_conductivity(maykut, T[k], S[k]) for k in 1:4]
    Kᶠ = column_values(thermodynamics.auxiliary.thermal_conductivity)

    # equal layers in series: harmonic mean at interior faces, the adjacent layer at the boundary faces
    @test Kᶠ[1] ≈ K[1]
    @test Kᶠ[5] ≈ K[4]
    @test Kᶠ[2:4] ≈ [2 * K[k-1] * K[k] / (K[k-1] + K[k]) for k in 2:4]
end

#####
##### Column time stepping
#####

function pure_ice_conductive_column(N; diffusivity = 1.0)
    grid = RectilinearGrid(size = N, z = SeaIceVerticalDiscretization((0, 1)), topology = (Flat, Flat, Bounded))

    relation = QuadraticLiquidusEnergyRelation(Float64)
    heat_capacity = relation.phase_transitions.density * relation.phase_transitions.heat_capacity

    thermodynamics = prescribed_salinity_enthalpy_thermodynamics(grid;
        relation,
        salinity_profile = 0.0,
        energy_transport = ConductiveTemperatureTransport(conductivity = diffusivity * heat_capacity),
        heat_boundary_conditions = insulating_boundaries())

    return thermodynamics, heat_capacity
end

function initialize_cosine_energy_mode!(thermodynamics, heat_capacity; base_energy = -2e7, amplitude = 1e5)
    set!(thermodynamics; bulk_salinity = 0.0, T = ζ -> (base_energy + amplitude * cos(pi * ζ)) / heat_capacity)
    return nothing
end

function spatial_manufactured_solution_error(N; dt = 0.01, diffusivity = 1.0)
    thermodynamics, heat_capacity = pure_ice_conductive_column(N; diffusivity)
    base_energy = -2e7
    amplitude = 1e5

    initialize_cosine_energy_mode!(thermodynamics, heat_capacity; base_energy, amplitude)
    column_step!(thermodynamics, insulating_fluxes(), dt)

    numerical_energy = column_values(thermodynamics.fields.internal_energy)
    exact_amplitude = amplitude / (1 + diffusivity * pi^2 * dt)
    expected_energy = [base_energy + exact_amplitude * cos(pi * (k - 0.5) / N) for k in 1:N]

    return maximum(abs.(numerical_energy .- expected_energy))
end

function temporal_manufactured_solution_error(dt; N = 128, final_time = 0.16, diffusivity = 1.0)
    thermodynamics, heat_capacity = pure_ice_conductive_column(N; diffusivity)
    base_energy = -2e7
    amplitude = 1e5
    steps = round(Int, final_time / dt)

    initialize_cosine_energy_mode!(thermodynamics, heat_capacity; base_energy, amplitude)

    for _ in 1:steps
        column_step!(thermodynamics, insulating_fluxes(), dt)
    end

    numerical_energy = column_values(thermodynamics.fields.internal_energy)
    discrete_eigenvalue = 4 * N^2 * sin(pi / (2N))^2
    exact_amplitude = amplitude * exp(-diffusivity * discrete_eigenvalue * final_time)
    expected_energy = [base_energy + exact_amplitude * cos(pi * (k - 0.5) / N) for k in 1:N]

    return maximum(abs.(numerical_energy .- expected_energy))
end

@testset "Column energy fixed-grid time step" begin
    grid = RectilinearGrid(size = 8, z = SeaIceVerticalDiscretization((0, 1)), topology = (Flat, Flat, Bounded))

    relation = QuadraticLiquidusEnergyRelation(Float64)
    energy_transport = ConductiveTemperatureTransport(conductivity = 2.0)
    dt = 5e3

    thermodynamics = prescribed_salinity_enthalpy_thermodynamics(grid;
        relation,
        salinity_profile = 0.0,
        energy_transport,
        heat_boundary_conditions = insulating_boundaries())

    set!(thermodynamics; bulk_salinity = 0.0, T = ζ -> -12 + 4ζ)

    initial_energy = column_integrated_energy(thermodynamics)
    initial_profile = column_values(thermodynamics.fields.internal_energy)

    column_step!(thermodynamics, insulating_fluxes(), dt)

    @test abs(column_integrated_energy(thermodynamics) - initial_energy) < 1e-7
    @test maximum(abs.(column_values(thermodynamics.fields.internal_energy) .- initial_profile)) > 1e5

    constant = prescribed_salinity_enthalpy_thermodynamics(grid;
        relation,
        salinity_profile = 0.0,
        energy_transport,
        heat_boundary_conditions = insulating_boundaries())

    set!(constant; bulk_salinity = 0.0, T = -10.0)
    constant_energy = column_integrated_energy(constant)
    constant_profile = column_values(constant.fields.internal_energy)

    column_step!(constant, insulating_fluxes(), dt)

    @test maximum(abs.(column_values(constant.fields.internal_energy) .- constant_profile)) < 1e-7
    @test abs(column_integrated_energy(constant) - constant_energy) < 1e-7
    @test maximum(abs.(column_values(constant.fields.temperature) .+ 10)) < 1e-12

    flux_forced = prescribed_salinity_enthalpy_thermodynamics(grid;
        relation,
        salinity_profile = 0.0,
        energy_transport = ConductiveTemperatureTransport(conductivity = 0.0),
        heat_boundary_conditions = insulating_boundaries())

    set!(flux_forced; bulk_salinity = 0.0, T = -10.0)
    flux_forced_energy = column_integrated_energy(flux_forced)
    column_step!(flux_forced, (top = 2.0, bottom = 0.5), 10.0)

    # Upward-positive fluxes: net energy gain is Δt·(Qᵇ − Qᵘ) = 10·(0.5 − 2.0).
    @test abs(column_integrated_energy(flux_forced) - flux_forced_energy - 10.0 * (0.5 - 2.0)) < 1e-8

    shortwave = ExponentialShortwaveAbsorption(surface_transmission = 3.0, attenuation_scale = 0.25)
    shortwave_forced = prescribed_salinity_enthalpy_thermodynamics(grid;
        relation,
        salinity_profile = 0.0,
        energy_transport = ConductiveTemperatureTransport(conductivity = 0.0),
        shortwave_absorption = shortwave,
        heat_boundary_conditions = insulating_boundaries())

    set!(shortwave_forced; bulk_salinity = 0.0, T = -10.0)
    shortwave_forced_energy = column_integrated_energy(shortwave_forced)
    compute_column_shortwave_flux!(shortwave_forced)

    @test column_values(shortwave_forced.auxiliary.shortwave_flux)[end] ≈ -3.0
    @test column_values(shortwave_forced.auxiliary.shortwave_flux)[1] ≈ -3.0 * exp(-4)

    column_step!(shortwave_forced, insulating_fluxes(), 100.0)
    expected_shortwave_change = 100.0 * 3.0 * (1 - exp(-4))

    @test abs(column_integrated_energy(shortwave_forced) - shortwave_forced_energy - expected_shortwave_change) < 1e-8

    base_temperature = -1.8
    top_flux = -3.0
    prescribed_base = prescribed_salinity_enthalpy_thermodynamics(grid;
        relation,
        salinity_profile = 0.0,
        energy_transport,
        heat_boundary_conditions = (top = FluxBoundary(), bottom = PrescribedTemperature(base_temperature)))

    set!(prescribed_base; bulk_salinity = 0.0, T = ζ -> -12 + 4ζ)

    # Reference backward-Euler temperature system for pure ice with a Dirichlet base and a flux top.
    initial_temperature = column_values(prescribed_base.fields.temperature)
    n = length(initial_temperature)
    Δz = 1 / n
    ρc = relation.phase_transitions.density * relation.phase_transitions.heat_capacity
    η = dt / (ρc * Δz)
    conductance = 2 * 2.0 / Δz
    interface_conductance = 2.0 / Δz
    matrix = zeros(n, n)
    rhs = copy(initial_temperature)

    for k in 1:n
        if k == 1     # Dirichlet base
            matrix[k, k] = 1 + η * (conductance + interface_conductance)
            matrix[k, k+1] = -η * interface_conductance
            rhs[k] += η * conductance * base_temperature
        elseif k == n # flux top: the upward-positive top flux enters as -Qᵘ
            matrix[k, k-1] = -η * interface_conductance
            matrix[k, k] = 1 + η * interface_conductance
            rhs[k] -= η * top_flux
        else          # interior
            matrix[k, k-1] = -η * interface_conductance
            matrix[k, k] = 1 + 2 * η * interface_conductance
            matrix[k, k+1] = -η * interface_conductance
        end
    end

    expected_temperature = matrix \ rhs

    column_step!(prescribed_base, (top = top_flux, bottom = 0.0), dt)

    @test maximum(abs.(column_values(prescribed_base.fields.temperature) .- expected_temperature)) < 1e-11
end

# Set the SeaIceVerticalDiscretization interfaces to a previous→current thickness change. `move = :top` keeps the
# base at `surface` and moves the surface (the default, e.g. surface melt/snow-ice); `move = :base` keeps the
# surface at `surface` and moves the base (basal congelation/melt).
function set_column_metric!(grid, previous, current; surface = 0, move = :top)
    z = grid.z
    if move === :top
        fill!(z.zᵇ⁻, surface); fill!(z.zᵇⁿ, surface)
        fill!(z.zᵗ⁻, surface + previous); fill!(z.zᵗⁿ, surface + current)
    else
        fill!(z.zᵗ⁻, surface); fill!(z.zᵗⁿ, surface)
        fill!(z.zᵇ⁻, surface - previous); fill!(z.zᵇⁿ, surface - current)
    end
    return nothing
end

@testset "Column energy moving-grid metric" begin
    grid = RectilinearGrid(size = 4, z = SeaIceVerticalDiscretization((0, 1)), topology = (Flat, Flat, Bounded))

    relation = QuadraticLiquidusEnergyRelation(Float64)
    no_transport = ConductiveTemperatureTransport(conductivity = 0.0)

    thermodynamics = prescribed_salinity_enthalpy_thermodynamics(grid;
        relation,
        salinity_profile = 0.0,
        energy_transport = no_transport,
        heat_boundary_conditions = insulating_boundaries())

    set!(thermodynamics; bulk_salinity = 0.0, T = -10.0)

    initial_energy = column_integrated_energy(thermodynamics)
    initial_profile = column_values(thermodynamics.fields.internal_energy)
    current_metric = 0.75

    set_column_metric!(grid, 1.0, current_metric)
    column_step!(thermodynamics, insulating_fluxes(), 10.0)

    @test column_integrated_energy(thermodynamics) ≈ current_metric * initial_energy
    @test column_values(thermodynamics.fields.internal_energy) ≈ initial_profile

    set_column_metric!(grid, 1.0, 1.0)
    set!(thermodynamics; bulk_salinity = 0.0, T = ζ -> -12 + 8ζ)
    nonuniform_initial_profile = column_values(thermodynamics.fields.internal_energy)
    source_faces = collect(range(0.0, 1.0; length = 5))
    contracted_faces = collect(range(0.0, 0.75; length = 5))
    expected_contracted_profile = conservative_column_remap(nonuniform_initial_profile, source_faces, contracted_faces)

    set_column_metric!(grid, 1.0, 0.75)
    column_step!(thermodynamics, insulating_fluxes(), 10.0)

    @test column_values(thermodynamics.fields.internal_energy) ≈ expected_contracted_profile

    set_column_metric!(grid, 1.0, 1.0)
    set!(thermodynamics; bulk_salinity = 0.0, T = ζ -> -12 + 8ζ)
    nonuniform_initial_profile = column_values(thermodynamics.fields.internal_energy)
    expanded_faces = collect(range(0.0, 1.25; length = 5))
    expected_expanded_profile = conservative_column_remap(nonuniform_initial_profile, source_faces, expanded_faces;
                                                          fill_value = last(nonuniform_initial_profile))

    set_column_metric!(grid, 1.0, 1.25)
    column_step!(thermodynamics, insulating_fluxes(), 10.0)

    @test column_values(thermodynamics.fields.internal_energy) ≈ expected_expanded_profile

    basal_grid = RectilinearGrid(size = 4, z = SeaIceVerticalDiscretization((0, 1)), topology = (Flat, Flat, Bounded))

    # Congelation lays down ice at the basal Dirichlet temperature; the swept enthalpy is the BL99 new-ice
    # enthalpy internal_energy(relation, Tᵇ, S). With zero conductivity the Dirichlet face adds nothing to the
    # interior solve, isolating the conservative basal-fill remap.
    basal_bottom_temperature = -1.8
    fill_energy = internal_energy(relation, basal_bottom_temperature, 0.0)
    basal_growth = prescribed_salinity_enthalpy_thermodynamics(basal_grid;
        relation,
        salinity_profile = 0.0,
        energy_transport = no_transport,
        heat_boundary_conditions = (top = FluxBoundary(), bottom = PrescribedTemperature(basal_bottom_temperature)))

    set_column_metric!(basal_grid, 1.0, 1.0; surface = 1.0, move = :base)
    set!(basal_growth; bulk_salinity = 0.0, T = ζ -> -12 + 8ζ)
    basal_initial_profile = column_values(basal_growth.fields.internal_energy)
    basal_growth_faces = collect(range(-0.25, 1.0; length = 5))
    expected_basal_growth_profile = conservative_column_remap(basal_initial_profile, source_faces, basal_growth_faces;
                                                              fill_value = fill_energy)

    set_column_metric!(basal_grid, 1.0, 1.25; surface = 1.0, move = :base)
    column_step!(basal_growth, insulating_fluxes(), 10.0)

    @test column_values(basal_growth.fields.internal_energy) ≈ expected_basal_growth_profile

    flux_forced = prescribed_salinity_enthalpy_thermodynamics(grid;
        relation,
        salinity_profile = 0.0,
        energy_transport = no_transport,
        heat_boundary_conditions = insulating_boundaries())

    set_column_metric!(grid, 1.0, 1.0)
    set!(flux_forced; bulk_salinity = 0.0, T = -10.0)
    flux_initial_energy = column_integrated_energy(flux_forced)

    set_column_metric!(grid, 1.0, 1.25)
    column_step!(flux_forced, (top = 2.0, bottom = 0.0), 10.0)

    # Upward-positive top flux removes energy: net change is Δt·(−Qᵘ) = −20.
    @test abs(column_integrated_energy(flux_forced) - 1.25 * flux_initial_energy + 20.0) < 1e-8

    salinity_grid = RectilinearGrid(size = 4, z = SeaIceVerticalDiscretization((0, 1)), topology = (Flat, Flat, Bounded))

    evolving = evolving_salinity_mushy_thermodynamics(salinity_grid;
        relation,
        energy_transport = no_transport,
        salinity_transport = NoSalinityTransport(),
        heat_boundary_conditions = insulating_boundaries())

    set!(evolving; bulk_salinity = 5.0, T = -10.0)
    initial_salt = column_integrated_salinity(evolving)
    initial_salinity = column_values(evolving.fields.bulk_salinity)

    set_column_metric!(salinity_grid, 1.0, 1.25)
    column_salinity_time_step!(evolving, 10.0)

    @test column_integrated_salinity(evolving) ≈ 1.25 * initial_salt
    @test column_values(evolving.fields.bulk_salinity) ≈ initial_salinity

    set_column_metric!(salinity_grid, 1.0, 1.0)
    set!(evolving; bulk_salinity = ζ -> 2 + 6ζ, T = -10.0)
    initial_salinity = column_values(evolving.fields.bulk_salinity)
    expected_salinity = conservative_column_remap(initial_salinity, source_faces, contracted_faces)

    set_column_metric!(salinity_grid, 1.0, 0.75)
    column_salinity_time_step!(evolving, 10.0)

    @test column_values(evolving.fields.bulk_salinity) ≈ expected_salinity
end

@testset "Column energy manufactured convergence" begin
    spatial_errors = [spatial_manufactured_solution_error(N) for N in (16, 32, 64)]
    spatial_slopes = log2.(spatial_errors[1:2] ./ spatial_errors[2:3])

    @test all(spatial_errors .< [30, 8, 2])
    @test all(spatial_slopes .> 1.8)

    temporal_errors = [temporal_manufactured_solution_error(dt) for dt in (0.04, 0.02, 0.01)]
    temporal_slopes = log2.(temporal_errors[1:2] ./ temporal_errors[2:3])

    @test all(temporal_errors .< [6000, 3200, 1700])
    @test all(temporal_slopes .> 0.9)
end

function salinity_variance(thermodynamics)
    salinity = column_values(thermodynamics.fields.bulk_salinity)
    mean_salinity = sum(salinity) / length(salinity)
    return sum(abs2, salinity .- mean_salinity) / length(salinity)
end

@testset "Column salinity fixed-grid time step" begin
    grid = RectilinearGrid(size = 8, z = SeaIceVerticalDiscretization((0, 1)), topology = (Flat, Flat, Bounded))

    relation = QuadraticLiquidusEnergyRelation(Float64)
    energy_transport = ConductiveTemperatureTransport(conductivity = 2.0)
    dt = 100

    evolving = evolving_salinity_mushy_thermodynamics(grid;
        relation,
        energy_transport,
        salinity_transport = BulkSalinityDiffusion(diffusivity = 1e-4),
        heat_boundary_conditions = insulating_boundaries())

    set!(evolving; bulk_salinity = ζ -> 5 + sin(2pi * ζ), T = -10.0)

    initial_salt = column_integrated_salinity(evolving)
    initial_salinity = column_values(evolving.fields.bulk_salinity)
    initial_variance = salinity_variance(evolving)

    column_salinity_time_step!(evolving, dt)

    @test abs(column_integrated_salinity(evolving) - initial_salt) < 1e-12
    @test salinity_variance(evolving) <= initial_variance + 1e-13
    @test maximum(abs.(column_values(evolving.fields.bulk_salinity) .- initial_salinity)) > 1e-3

    fixed = prescribed_salinity_enthalpy_thermodynamics(grid;
        relation,
        salinity_profile = 0.0,
        energy_transport,
        heat_boundary_conditions = insulating_boundaries())

    no_transport = evolving_salinity_mushy_thermodynamics(grid;
        relation,
        energy_transport,
        salinity_transport = NoSalinityTransport(),
        heat_boundary_conditions = insulating_boundaries())

    set!(fixed; bulk_salinity = ζ -> 4 + ζ, T = ζ -> -15 + 3ζ)
    set!(no_transport; bulk_salinity = ζ -> 4 + ζ, T = ζ -> -15 + 3ζ)

    initial_no_transport_salinity = column_values(no_transport.fields.bulk_salinity)

    for _ in 1:100
        column_step!(fixed, insulating_fluxes(), 1000)
        column_step!(no_transport, insulating_fluxes(), 1000)
    end

    @test maximum(abs.(column_values(fixed.fields.internal_energy) .- column_values(no_transport.fields.internal_energy))) < 1e-10
    @test maximum(abs.(column_values(fixed.fields.temperature) .- column_values(no_transport.fields.temperature))) < 1e-10
    @test maximum(abs.(column_values(no_transport.fields.bulk_salinity) .- initial_no_transport_salinity)) == 0
    @test maximum(abs.(column_values(fixed.fields.bulk_salinity) .- initial_no_transport_salinity)) == 0
end

@testset "Nonlinear column conduction at one 90-minute ice step" begin
    Nz = 8
    Δz = 1 / Nz
    Δt = 90 * 60.0
    grid = RectilinearGrid(Float64; size = Nz, z = SeaIceVerticalDiscretization((0, 1)),
                           topology = (Flat, Flat, Bounded))
    relation = FixedSalinityBrinePocketEnergyRelation(Float64)
    thermodynamics = prescribed_salinity_enthalpy_thermodynamics(grid;
        relation, salinity_profile = FixedDrainedIceSalinityProfile(Float64),
        energy_transport = ConductiveTemperatureTransport(conductivity = BrinePocketConductivity(Float64)),
        heat_boundary_conditions = insulating_boundaries())
    set!(thermodynamics; T = z -> -2 - 18z)

    initial_energy = column_values(thermodynamics.fields.internal_energy)
    initial_temperature = column_values(thermodynamics.fields.temperature)
    compute_column_thermodynamic_diagnostics!(thermodynamics)
    compute_column_transport_coefficients!(thermodynamics)
    assemble_column_energy_system!(thermodynamics, insulating_fluxes(), TEST_CLOCK, NO_FIELDS, CONSOLIDATED, Δt)

    # Each side of a conductive face has its own dT/dE. A face-averaged value
    # does not give the Jacobian of the two-layer heat flux near melting.
    matrix = dense_column_energy_matrix(thermodynamics)
    K = column_values(thermodynamics.auxiliary.thermal_conductivity)
    TE = column_values(thermodynamics.fields.temperature_energy_derivative)
    for k in 1:Nz-1
        @test isapprox(matrix[k, k+1], -Δt * K[k+1] * TE[k+1] / Δz^2; rtol = 1e-12)
        @test isapprox(matrix[k+1, k], -Δt * K[k+1] * TE[k] / Δz^2; rtol = 1e-12)
    end

    column_step!(thermodynamics, insulating_fluxes(), Δt)
    final_energy = column_values(thermodynamics.fields.internal_energy)
    final_temperature = column_values(thermodynamics.fields.temperature)
    compute_column_transport_coefficients!(thermodynamics)
    K = column_values(thermodynamics.auxiliary.thermal_conductivity)
    F = zeros(Nz + 1)
    for k in 2:Nz
        F[k] = K[k] * (final_temperature[k] - final_temperature[k-1]) / Δz
    end
    residual = [final_energy[k] - initial_energy[k] - Δt * (F[k+1] - F[k]) / Δz for k in 1:Nz]
    @test maximum(abs, residual) < 20 # J/m³, versus O(10⁶) J/m³ conductive tendencies
    @test minimum(final_temperature) >= minimum(initial_temperature) - 1e-5
    @test maximum(final_temperature) <= maximum(initial_temperature) + 1e-5
    @test isapprox(sum(final_energy), sum(initial_energy); atol = 1e-3)
end

@testset "Steady linear temperature with saline enthalpy" begin
    for FT in (Float32, Float64), salinity in (FT(4), FixedDrainedIceSalinityProfile(FT))
        grid = RectilinearGrid(CPU(), FT; size = 8,
                               z = SeaIceVerticalDiscretization((0, 1)),
                               topology = (Flat, Flat, Bounded))
        th = prescribed_salinity_enthalpy_thermodynamics(grid;
            relation = FixedSalinityBrinePocketEnergyRelation(FT),
            salinity_profile = salinity,
            energy_transport = ConductiveTemperatureTransport(conductivity = FT(2)),
            heat_boundary_conditions = (bottom = PrescribedTemperature(FT(-3)),
                                        top = PrescribedTemperature(FT(-0.3))))
        set!(th; bulk_salinity = salinity, T = z -> -3 + 2.7z)
        initial_temperature = copy(interior(th.fields.temperature))
        column_step!(th, insulating_fluxes(), FT(100000))
        drift = maximum(abs, interior(th.fields.temperature) .- initial_temperature)
        @test drift <= 100eps(FT) * maximum(abs, initial_temperature)
    end
end

@testset "Column motion across several layers" begin
    for FT in (Float32, Float64), (previous, current) in ((0.1, 0.05), (0.05, 0.1)), faces in ((0, 1), (10, 11))
        grid = RectilinearGrid(CPU(), FT; size = 8, z = SeaIceVerticalDiscretization(faces), topology = (Flat, Flat, Bounded))
        relation = FixedSalinityBrinePocketEnergyRelation(FT)
        energy_transport = ConductiveTemperatureTransport(FT; conductivity = 0)
        heat_boundary_conditions = (top = FluxBoundary(), bottom = FluxBoundary())
        th = prescribed_salinity_enthalpy_thermodynamics(grid; salinity_profile = 0,
            relation, energy_transport, heat_boundary_conditions)
        initial = FT[-2, -20, -20, -20, -20, -20, -20, -20]
        expected = previous > current ? fill(FT(-20), 8) : FT[-2, -2, -2, -2, -11, -20, -20, -20]
        set!(th; T = reshape(initial, 1, 1, 8))
        grid.z.zᵗⁿ .= 0; grid.z.zᵗ⁻ .= 0
        grid.z.zᵇⁿ .= FT(-current); grid.z.zᵇ⁻ .= FT(-previous)
        column_energy_time_step!(th, (top = FT(0), bottom = FT(0)), Clock(time = FT(0)), NamedTuple(), ConstantField(FT(0)), FT(5400))
        @test vec(Array(interior(th.fields.temperature))) ≈ expected
        @test Oceananigans.Grids.znode(1, 1, 1, grid, Center(), Center(), Face()) ≈ FT(-current)

        salt = evolving_salinity_mushy_thermodynamics(grid; relation, energy_transport,
            salinity_transport = NoSalinityTransport(), heat_boundary_conditions)
        set!(salt; bulk_salinity = reshape(-initial, 1, 1, 8), T = FT(-5))
        column_salinity_time_step!(salt, FT(5400))
        @test vec(Array(interior(salt.fields.bulk_salinity))) ≈ -expected
    end
end
