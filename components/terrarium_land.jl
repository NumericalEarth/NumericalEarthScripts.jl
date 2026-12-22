# A Terrarium land without vegetation on the rings `land_rings`, 10 soil layers half saturated, in a quasi-steady
# thermal state below the ERA5 skin temperature at `start_date`, with its skin temperature (ᵒC) and its sensible and
# latent heat (W m⁻², upward), `land_fields`, for the output.

land_grid = ColumnRingGrid(arch, Float64, ExponentialSpacing(N = 10), land_rings)

surface_temperature = zeros(land_grid.rings)
Oceananigans.set!(surface_temperature, Metadatum(:skin_temperature; dataset = ERA5HourlySingleLevel(), date = start_date))
surface_temperature.data .-= 273.15

inputs      = InputSources(InputSource(land_grid, surface_temperature; name = :initial_surface_temperature,
                                       domain = Terrarium.Ground(), units = u"°C"))
initializer = SoilInitializer(Float64; energy = QuasiThermalSteadyState(Float64; Qgeo = 0.05),
                              hydrology = DefaultInitializer(Float64))
land        = land_simulation(land_grid; vegetation = nothing, initializer, inputs,
                              initializers = (; saturation_water_ice = 0.5))

land_fields = (; T  = land.model.state.skin_temperature,
                 Qˢ = land.model.state.sensible_heat_flux,
                 Qˡ = land.model.state.latent_heat_flux)
