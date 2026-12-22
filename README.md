# NumericalEarthScripts.jl

Historical coupled simulations, 1980–2014, with [NumericalEarth.jl](https://github.com/NumericalEarth/NumericalEarth.jl):
SpeedyWeather at T64 with 32 σ levels over the ORCA one-degree ocean and its sea ice, with a slab land or Terrarium.

| Script | Land | Surface fluxes |
|---|---|---|
| `speedy_slab_land.jl` | `SlabLand` on a 2ᵒ latitude–longitude grid | NumericalEarth's similarity theory |
| `speedy_slab_land_sea_spray.jl` | `SlabLand` | the same, with sea-spray fluxes over the ocean |
| `speedy_terrarium.jl` | Terrarium on Speedy's rings, closing its own surface energy balance | NumericalEarth's over the ocean and the ice; Terrarium's over the land, with the coupler's aerodynamics |

Each script includes its pieces: `ocean_sea_ice.jl`, `speedy_atmosphere.jl`, `slab_land.jl` or `terrarium_land.jl`,
`sea_spray.jl`, and `historical_simulation.jl`, which adds the outputs and the checkpoints and runs.

## Running

```
julia --project=. speedy_slab_land.jl
```

runs on a GPU when CUDA is functional. A run started again in its directory picks up its latest checkpoint;
`STOP_ITERATION` and `WALL_TIME_LIMIT` (seconds) end a job early. `historical.sh <name> <gpu>` runs one script on one GPU
of a machine without a scheduler and renders it at the end; `historical.sbatch` does the same under Slurm. Both set the
machine's own paths: edit them for another machine. Julia 1.12 (`Manifest-v1.12.toml`): on 1.13 the coupler's flux
kernel does not compile for the GPU.

## Inputs

Downloaded on first use by NumericalEarth's `DataWrangling`: ERA5 (temperature and humidity on pressure levels, skin
temperature and sea-ice concentration at the start; a key of the Climate Data Store in `~/.cdsapirc`), the EN4 analysis,
the GLORYS sea-ice thickness of January 1993 (a Copernicus Marine login), SeaWiFS chlorophyll, the eORCA1 mesh and
bathymetry, and JRA55 rivers.

## Outputs

Monthly means of the ocean surface, the sea ice, the free surface, the atmosphere–ocean fluxes and the land, annual
means of the ocean interior, daily snapshots of the surface, and a checkpoint every simulated year. From a run's
directory,

```
julia --project=<this repository> historical_render.jl <name>
```

draws the last month in `<name>_monthly.png`, every month in `<name>_monthly.mp4`, and the daily snapshots in
`<name>_daily.mp4`.
