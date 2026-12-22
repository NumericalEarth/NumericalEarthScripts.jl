# A Terrarium land on the rings `land_rings`, 10 soil layers half saturated, in a quasi-steady thermal state below the
# ERA5 skin temperature at `start_date`, with vegetation of the ERA5-Land daily leaf area index climatology of high
# vegetation, and its skin temperature (ᵒC) and its sensible and latent heat (W m⁻², upward), `land_fields`, for the
# output.

using Rasters

land_grid = ColumnRingGrid(arch, Float64, ExponentialSpacing(N = 10), land_rings)

surface_temperature = zeros(land_grid.rings)
Oceananigans.set!(surface_temperature, Metadatum(:skin_temperature; dataset = ERA5HourlySingleLevel(), date = start_date))
surface_temperature.data .-= 273.15

# The land clock counts seconds from `start_date` and the climatology starts on January 1st.
@assert dayofyear(start_date) == 1

leaf_area_index_asset = ERA5LandLeafAreaIndex(Terrarium.N72)
leaf_area_index_data  = Float64.(Array(Terrarium.load_asset(leaf_area_index_asset, "lai_hv"; NF = Float64, fill_value = 0.0)))
leaf_area_index_data  = reshape(leaf_area_index_data, :, size(leaf_area_index_data, 3))
leaf_area_index_rings = RingGrids.Field(leaf_area_index_data, Terrarium.native_grid(leaf_area_index_asset))
leaf_area_index_rings = RingGrids.interpolate(land_rings, Oceananigans.Architectures.on_architecture(arch, leaf_area_index_rings))
leaf_area_index       = FieldTimeSeries(leaf_area_index_rings, land_grid, (0:size(leaf_area_index_data, 2) - 1) .* days;
                                        time_indexing = Cyclical(365.25days))

inputs      = InputSources(InputSource(land_grid, surface_temperature; name = :initial_surface_temperature,
                                       domain = Terrarium.Ground(), units = u"°C"),
                           InputSource(leaf_area_index; name = :leaf_area_index, domain = Terrarium.Canopy()))
initializer = SoilInitializer(Float64; energy = QuasiThermalSteadyState(Float64; Qgeo = 0.05),
                              hydrology = DefaultInitializer(Float64))
land        = land_simulation(land_grid; vegetation = PrescribedVegetation(Float64), initializer, inputs,
                              initializers = (; saturation_water_ice = 0.5))

land_fields = (; T  = land.model.state.skin_temperature,
                 Qˢ = land.model.state.sensible_heat_flux,
                 Qˡ = land.model.state.latent_heat_flux)
