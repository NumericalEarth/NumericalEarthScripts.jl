# A SpeedyWeather atmosphere at T64, about 1.9°, with 32 layers, the lowest about 22 m above the surface, and a 20-minute
# time step, its clock at `start_date`, its temperature and humidity from ERA5 at `start_date`.

speedy_architecture = arch isa Oceananigans.GPU ? SpeedyWeather.GPU() : SpeedyWeather.CPU()

spectral_grid = SpeedyWeather.SpectralGrid(; NF = Float64, truncation = 64, nlayers = 32, Grid = FullClenshawGrid,
                                             architecture = speedy_architecture)

# σ of the layer interfaces at s ∈ [0, 1], the fraction of the layers from the top: Frierson's profile with thinner layers
# near the surface
sigma_profile(s) = exp(-5 * (0.032 * (1 - s) + 0.968 * (1 - s)^3))

vertical_coordinates = SpeedyWeather.SigmaCoordinates(spectral_grid, sigma_profile)
geometry             = SpeedyWeather.Geometry(spectral_grid; vertical_coordinates)
time_stepping        = SpeedyWeather.Leapfrog(spectral_grid; Δt_at_T32 = Minute(40))
atmosphere           = atmosphere_simulation(spectral_grid; time_stepping, geometry)

atmosphere.model.feedback.verbose = false
SpeedyWeather.set!(atmosphere.variables.prognostic.clock; time = start_date, start = start_date)

Oceananigans.set!(atmosphere, MetadataSet((:temperature, :specific_humidity); dataset = ERA5HourlyPressureLevels(),
                                          date = start_date))
