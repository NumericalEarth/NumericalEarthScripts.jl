# The historical simulation of speedy_slab_land.jl with the sea-spray enthalpy flux of sea_spray.jl added to the
# atmosphere–ocean coupling: a new interface flux defined here, outside NumericalEarth.

using Oceananigans, Oceananigans.Units, NumericalEarth, SpeedyWeather, ConservativeRegridding, CUDA
using CopernicusClimateDataStore, CopernicusMarine
using Dates, Printf

name       = "speedy_slab_land_sea_spray"
arch       = CUDA.functional() ? Oceananigans.GPU() : Oceananigans.CPU()
start_date = DateTime(1980, 1, 1)
stop_date  = DateTime(2015, 1, 1)

include("../components/ocean_sea_ice.jl")
include("../components/speedy_atmosphere.jl")
include("../components/slab_land.jl")
include("../components/sea_spray.jl")

earth_model = EarthSystemModel((; atmosphere, land, sea_ice, ocean); interfaces = sea_spray_interfaces(atmosphere, ocean))

Δt = 20minutes
include("../components/historical_simulation.jl")
