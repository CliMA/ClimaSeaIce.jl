using
  Documenter,
  DocumenterCitations,
  Literate,
  ClimaSeaIce

ENV["DATADEPS_ALWAYS_ACCEPT"] = "true"

#####
##### Generate examples
#####

const EXAMPLES_DIR = joinpath(@__DIR__, "..", "examples")
const OUTPUT_DIR   = joinpath(@__DIR__, "src/literated")

example_scripts = [
    "freezing_bucket.jl",
    "melting_in_spring.jl",
    "freezing_of_a_lake.jl",
    "column_energy_comparison.jl",
    "slab_versus_layered_thermodynamics.jl",
    "ice_advected_by_anticyclone.jl",
    "one_dimensional_ice_advection.jl",
    "marginal_ice_advection.jl",
    "landfast_sea_ice.jl",
    "ice_advected_past_an_obstacle.jl",
    "arctic_basin_seasonal_cycle.jl"
]

for filename in example_scripts
    filepath = joinpath(EXAMPLES_DIR, filename)
    Literate.markdown(filepath, OUTPUT_DIR; flavor = Literate.DocumenterFlavor())
end

example_pages = [
    "Freezing bucket" => "literated/freezing_bucket.md",
    "Melting in Spring" => "literated/melting_in_spring.md",
    "Freezing of a Lake" => "literated/freezing_of_a_lake.md",
    "Column energy comparison" => "literated/column_energy_comparison.md",
    "Slab versus layered thermodynamics" => "literated/slab_versus_layered_thermodynamics.md",
    "Ice advected by anticyclone" => "literated/ice_advected_by_anticyclone.md",
    "One-dimensional ice advection" => "literated/one_dimensional_ice_advection.md",
    "Marginal sea ice advection" => "literated/marginal_ice_advection.md",
    "Landfast sea ice" => "literated/landfast_sea_ice.md",
    "Ice advected past an obstacle" => "literated/ice_advected_past_an_obstacle.md",
    "Arctic basin seasonal cycle" => "literated/arctic_basin_seasonal_cycle.md"
]

#####
##### Build and deploy docs
#####

format = Documenter.HTML(
  collapselevel = 2,
     prettyurls = get(ENV, "CI", nothing) == "true",
      canonical = "https://clima.github.io/ClimaSeaIceDocumentation/dev/",
         assets = ["assets/citations.css"],
)

bibliography = CitationBibliography(joinpath(@__DIR__, "climaseaice.bib"), style = :authoryear)

pages = [
    "Home" => "index.md",

    "Physics" => [
        "Thermodynamics" => "physics/thermodynamics.md",
        "Column energy thermodynamics" => "physics/column_energy_thermodynamics.md",
        "Layered snow + ice implementation" => "physics/layered_snow_ice_implementation.md",
        "Dynamics and Rheology" => "physics/dynamics_and_rheology.md",
        "Discrete strain and stress" => "physics/discrete_strain_and_stress.md",
    ],

    "Examples" => example_pages,
    "Timestepping" => "timestepping.md",
    "References" => "references.md",

    "Library" => [
        "Contents"       => "library/outline.md",
        "Public"         => "library/public.md",
        "Private"        => "library/internals.md",
        "Function index" => "library/function_index.md",
        ],
]

makedocs(
    sitename = "ClimaSeaIce.jl",
     modules = [ClimaSeaIce],
      format = format,
       pages = pages,
     doctest = true,
       draft = false,
    warnonly = [:cross_references],
       clean = true,
   checkdocs = :exports,
     plugins = [bibliography]
)

@info "Clean up temporary .jld2/.nc files created by doctests..."

"""
    recursive_find(directory, pattern)

Return list of filepaths within `directory` that contains the `pattern::Regex`.
"""
recursive_find(directory, pattern) =
    mapreduce(vcat, walkdir(directory)) do (root, dirs, files)
        joinpath.(root, filter(contains(pattern), files))
    end

files = []
for pattern in [r"\.jld2", r"\.nc"]
    global files = vcat(files, recursive_find(@__DIR__, pattern))
end

for file in files
    rm(file)
end

deploydocs(repo = "github.com/CliMA/ClimaSeaIce.jl",
           deploy_repo = "github.com/CliMA/ClimaSeaIceDocumentation",
           devbranch = "main",
           push_preview = true)
