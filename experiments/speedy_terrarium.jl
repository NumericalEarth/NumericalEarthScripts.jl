# A historical simulation, 1980–2014: SpeedyWeather at T64 over a Terrarium land on its own rings, with the ocean and
# the sea ice of NumericalEarth's one-degree example.

using Oceananigans, Oceananigans.Units, NumericalEarth, SpeedyWeather, Terrarium, ConservativeRegridding, CUDA
using CopernicusClimateDataStore, CopernicusMarine
using Dates, Printf

name       = "speedy_terrarium"
arch       = CUDA.functional() ? Oceananigans.GPU() : Oceananigans.CPU()
start_date = DateTime(1980, 1, 1)
stop_date  = DateTime(2015, 1, 1)

include("../components/ocean_sea_ice.jl")
include("../components/speedy_atmosphere.jl")

land_rings = spectral_grid.grid
include("../components/terrarium_land.jl")

earth_model = EarthSystemModel((; atmosphere, land, sea_ice, ocean))

Δt = 20minutes
include("../components/historical_simulation.jl")
