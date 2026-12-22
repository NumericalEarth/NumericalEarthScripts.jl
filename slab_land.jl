# A slab land on a 2° latitude-longitude grid at the ERA5 skin temperature of `start_date`, its bucket half full, with
# its temperature and water storage, `land_fields`, for the output.

land_grid = LatitudeLongitudeGrid(arch; size = (180, 90), longitude = (0, 360), latitude = (-90, 90),
                                  topology = (Periodic, Bounded, Flat))

land = SlabLand(land_grid)
Oceananigans.set!(land.temperature, Metadatum(:skin_temperature; dataset = ERA5HourlySingleLevel(), date = start_date))
Oceananigans.set!(land; M = 75)

land_fields = (; T = land.temperature, M = land.water_storage)
