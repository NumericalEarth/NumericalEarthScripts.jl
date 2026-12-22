# NumericalEarthScripts.jl

Historical coupled simulations, 1980–2014, built with [NumericalEarth.jl](https://github.com/NumericalEarth/NumericalEarth.jl):
an atmosphere, an ocean, sea ice and a land, each on its own grid, coupled through NumericalEarth's `EarthSystemModel`.

![January 1980, day by day](media/january_1980_ocean_and_terrarium_daily.gif)

*January 1980, daily, from `speedy_terrarium.jl`: the sea surface temperature and Terrarium's skin temperature (white:
the sea-ice edge), and the sensible and latent heat the surface gives the atmosphere.*

## The coupled model

| Component | Model | Grid |
|---|---|---|
| Atmosphere | [SpeedyWeather.jl](https://github.com/SpeedyWeather/SpeedyWeather.jl) 0.26, primitive equations with moisture | T64, 32 σ levels, on 256 × 127 Clenshaw rings |
| Ocean | [Oceananigans.jl](https://github.com/CliMA/Oceananigans.jl), hydrostatic with a split-explicit free surface | ORCA one degree, 100 levels |
| Sea ice | [ClimaSeaIce.jl](https://github.com/CliMA/ClimaSeaIce.jl) | the ocean's grid |
| Land | NumericalEarth's `SlabLand`, or [Terrarium.jl](https://github.com/NumericalEarth/Terrarium.jl) | 2ᵒ latitude–longitude, or Speedy's rings |

The surface fluxes are computed on an exchange grid that intersects the components' grids, with Monin–Obukhov
similarity theory over the ocean and the ice. Terrarium closes its own surface energy balance (its skin temperature,
evapotranspiration, albedo and emissivity); the coupler gives it the aerodynamics and passes its fluxes to the atmosphere.

## Experiments

| Script | Land | Over the ocean |
|---|---|---|
| `experiments/speedy_slab_land.jl` | `SlabLand`, a bucket at the ERA5 skin temperature | similarity theory |
| `experiments/speedy_slab_land_sea_spray.jl` | `SlabLand` | similarity theory with sea-spray fluxes |
| `experiments/speedy_terrarium.jl` | Terrarium, 10 soil layers, no vegetation | similarity theory |

All start on 1 January 1980: the atmosphere from ERA5, the ocean from EN4, the sea-ice concentration from ERA5 and its
thickness from GLORYS, and step every 20 minutes.

## Status

The runs are under way on NVIDIA TITAN V GPUs; one run alone on a GPU does about six simulated years per day.

![The slab-land run, monthly means, 1980–1984](media/speedy_slab_land_monthly_1980_1984.gif)

The ocean loses heat: in January 1980 the ice-free ocean takes −4 W m⁻² against ERA5's +28, with too little downwelling
longwave poleward of 50ᵒ and too much evaporation at 0–20ᵒN. The global mean sea surface temperature falls from 18.4 to
14.3 ᵒC over the first four and a half years, more slowly each year, and the winter sea ice reaches up to twice what is
observed.

![January 1980 over the ice-free ocean, against ERA5](media/january_1980_ocean_fluxes_vs_era5.png)

Over land, Terrarium halves the January cold bias of the slab land (−2.9 K against −5.4 K north of 60ᵒS); it
evaporates too much over the deserts, whose soil starts half saturated.

![January 1980 over land, Terrarium against ERA5](media/january_1980_terrarium_land_vs_era5.png)

## Running

```
julia +1.12 --project=. experiments/speedy_slab_land.jl
```

runs on a GPU when CUDA is functional. Use Julia 1.12 (`Manifest-v1.12.toml`): on 1.13 the coupler's flux kernel does
not compile for the GPU. A run started again in its directory picks up its latest checkpoint; `STOP_ITERATION` and
`WALL_TIME_LIMIT` (seconds) end a job early.

- `launch/historical.sh <name> <gpu>` runs `experiments/<name>.jl` on one GPU of a machine without a scheduler, and
  renders it at the end.
- `launch/historical.sbatch` does the same under Slurm, submitting the next job before the time limit; its partition
  and GPU are those of MIT's ORCD.

Both take Julia from `JULIA` (default `julia +1.12`) and keep the caller's `JULIA_DEPOT_PATH`.

## Layout

```
experiments/   one script per configuration
components/    the ocean and sea ice, the Speedy atmosphere, the two lands, sea spray,
               and historical_simulation.jl, which adds the outputs and checkpoints and runs
analysis/      historical_render.jl
launch/        historical.sh, historical.sbatch
media/         the figures of this page
```

## Inputs

Downloaded on first use by NumericalEarth's `DataWrangling`: ERA5 (a Climate Data Store key in `~/.cdsapirc`), the EN4
analysis, the GLORYS sea-ice thickness (a Copernicus Marine login), SeaWiFS chlorophyll, the eORCA1 mesh and bathymetry,
and JRA55 rivers.

## Outputs

Monthly means of the ocean surface, the sea ice, the free surface, the atmosphere–ocean fluxes and the land; annual
means of the ocean interior; daily snapshots of the surface; and a checkpoint every simulated year. From a run's
directory,

```
julia +1.12 --project=<this repository> <this repository>/analysis/historical_render.jl <name>
```

draws the last month in `<name>_monthly.png`, every month in `<name>_monthly.mp4`, and the daily snapshots in
`<name>_daily.mp4`.
