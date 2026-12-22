# The coupled simulation of `earth_model` from `start_date` to `stop_date` at time step `Δt`: the water of the ocean and
# the sea ice held at its initial value, monthly means of the ocean surface, the sea ice, the atmosphere–ocean fluxes
# and the `land_fields` of the land, daily snapshots of the sea surface temperature, the sea ice, the sensible and
# latent heat fluxes and the land, annual means of the ocean interior, and a checkpoint every simulated year and at
# the end of each job, which the next job picks up. `STOP_ITERATION` and `WALL_TIME_LIMIT` (seconds) end a job early.

stop_time  = Second(stop_date - start_date).value
simulation = Oceananigans.Simulation(earth_model; Δt, stop_time,
                                     stop_iteration  = parse(Int, get(ENV, "STOP_ITERATION", string(typemax(Int)))),
                                     wall_time_limit = parse(Float64, get(ENV, "WALL_TIME_LIMIT", "Inf")))

add_callback!(simulation, TotalWaterNormalization(earth_model), IterationInterval(1))

wall_time  = Ref(time_ns())
model_time = Ref(0.0)

function progress(simulation)
    ocean   = simulation.model.components.ocean.model
    sea_ice = simulation.model.components.sea_ice.model
    u, v, w = ocean.velocities
    T       = ocean.tracers.T

    elapsed = 1e-9 * (time_ns() - wall_time[])
    sypd    = (time(simulation) - model_time[]) / elapsed / 365

    @info @sprintf("%s, iteration %d, max|u| (%.2f, %.2f, %.2e) m s⁻¹, T ∈ [%.1f, %.1f] ᵒC, max hⁱ %.1f m, SYPD %.3f",
                   start_date + Second(round(Int, time(simulation))), iteration(simulation),
                   maximum(abs, u), maximum(abs, v), maximum(abs, w), minimum(T), maximum(T),
                   maximum(sea_ice.ice_thickness), sypd)

    # stderr into a file is buffered: without the flush the log shows the run only at its end
    flush(stderr)

    wall_time[]  = time_ns()
    model_time[] = time(simulation)

    return nothing
end

add_callback!(simulation, progress, IterationInterval(100))

monthly = AveragedTimeInterval(365days / 12)
annual  = AveragedTimeInterval(365days)

ocean_model   = ocean.model
sea_ice_model = sea_ice.model
fluxes        = earth_model.exchanger.boundaries.ocean.atmosphere_ocean
Nz            = size(ocean_model.grid, 3)

ocean_fields = merge(ocean_model.velocities, ocean_model.tracers)

simulation.output_writers[:surface] = JLD2Writer(ocean_model, ocean_fields; schedule = monthly, indices = (:, :, Nz),
                                                 filename = name * "_ocean_surface")

simulation.output_writers[:free_surface] = JLD2Writer(ocean_model, (; η = ocean_model.free_surface.displacement);
                                                      schedule = monthly, filename = name * "_free_surface")

simulation.output_writers[:interior] = JLD2Writer(ocean_model, ocean_fields; schedule = annual,
                                                  filename = name * "_ocean_interior")

simulation.output_writers[:sea_ice] = JLD2Writer(sea_ice_model, (; h = sea_ice_model.ice_thickness,
                                                                   ℵ = sea_ice_model.ice_concentration);
                                                 schedule = monthly, filename = name * "_sea_ice")

simulation.output_writers[:fluxes] = JLD2Writer(ocean_model, fluxes; schedule = monthly,
                                                filename = name * "_atmosphere_ocean_fluxes")

simulation.output_writers[:land] = JLD2Writer(ocean_model, land_fields; schedule = monthly, filename = name * "_land")

daily_surface = (; T  = view(ocean_model.tracers.T, :, :, Nz),
                   h  = sea_ice_model.ice_thickness,
                   ℵ  = sea_ice_model.ice_concentration,
                   Qˢ = fluxes.sensible_heat,
                   Qˡ = fluxes.latent_heat)

simulation.output_writers[:daily_surface] = JLD2Writer(ocean_model, daily_surface; schedule = TimeInterval(1days),
                                                       filename = name * "_daily_surface")

simulation.output_writers[:daily_land] = JLD2Writer(ocean_model, land_fields; schedule = TimeInterval(1days),
                                                    filename = name * "_daily_land")

simulation.output_writers[:checkpointer] = Checkpointer(earth_model; schedule = TimeInterval(365days),
                                                        prefix = name * "_checkpoint")

pickup = any(startswith(name * "_checkpoint"), readdir())

Oceananigans.run!(simulation; pickup, checkpoint_at_end = true)
