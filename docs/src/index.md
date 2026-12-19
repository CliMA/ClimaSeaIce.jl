```@eval
using Markdown
using ClimaSeaIce

readme_path = joinpath(dirname(dirname(pathof(ClimaSeaIce))), "README.md")
Markdown.parse(read(readme_path, String))
```

## Where to go next

- [Thermodynamics](physics/thermodynamics.md) and [Dynamics and rheology](physics/dynamics_and_rheology.md) describe
  the physics, and [Timestepping](timestepping.md) how a step is split between them.
- The [examples](literated/freezing_bucket.md) start from a single freezing column and build up to basin-scale runs.
- The [public API](library/public.md) lists every exported type and function.
