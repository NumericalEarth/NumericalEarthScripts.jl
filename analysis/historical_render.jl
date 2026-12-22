# The monthly means of the historical run `<name>`, from its run directory as
#
#     julia --project=<this repository> <this repository>/analysis/historical_render.jl <name>
#
# the last month with the global mean SST and the sea-ice extent of every month in `<name>_monthly.png`, and every month
# in `<name>_monthly.mp4`. The maps are in the index space of the ORCA grid, but for the land's own field on the land's
# grid, where a cell is land if most of the ORCA cells in it are: the water storage of a slab land on its
# latitude–longitude grid, or the latent heat of Terrarium on the rings of a `FullClenshawGrid`. The land, when the run
# writes `<name>_land.jld2`, fills the land cells of the surface temperature, blank in the months before the land output
# starts. The daily snapshots, when the run writes them, go into `<name>_daily.mp4`.

using Oceananigans, CairoMakie, JLD2, Printf, Dates
using Oceananigans.Operators: Azᶜᶜᶜ

name = ARGS[1]

temperature       = FieldTimeSeries(name * "_ocean_surface.jld2", "T")
salinity          = FieldTimeSeries(name * "_ocean_surface.jld2", "S")
velocity          = FieldTimeSeries(name * "_ocean_surface.jld2", "u")
free_surface      = FieldTimeSeries(name * "_free_surface.jld2", "η")
ice_thickness     = FieldTimeSeries(name * "_sea_ice.jld2", "h")
ice_concentration = FieldTimeSeries(name * "_sea_ice.jld2", "ℵ")
sensible_heat     = FieldTimeSeries(name * "_atmosphere_ocean_fluxes.jld2", "sensible_heat")
latent_heat       = FieldTimeSeries(name * "_atmosphere_ocean_fluxes.jld2", "latent_heat")

# A slab land writes its temperature (K) and water storage `M`; Terrarium its skin temperature (ᵒC) and latent heat `Qˡ`.
land_file = name * "_land.jld2"
land      = nothing
if isfile(land_file)
    slab_land = JLD2.jldopen(file -> haskey(file["timeseries"], "M"), land_file)
    if slab_land
        land = (; T = FieldTimeSeries(land_file, "T"), field = FieldTimeSeries(land_file, "M"), offset = 273.15,
                  label = "land water storage (kg m⁻²)", colormap = :deep, colorrange = (0, 150))
    else
        land = (; T = FieldTimeSeries(land_file, "T"), field = FieldTimeSeries(land_file, "Qˡ"), offset = 0,
                  label = "land latent heat flux, upward (W m⁻²)", colormap = :balance, colorrange = (-300, 300))
    end
end

# A land on a latitude–longitude grid, or Terrarium's columns on the rings of a `FullClenshawGrid`: N = 4h (2h − 1)
# columns, 4h longitudes on each of its 2h − 1 rings from north to south.
land_coordinates(grid::LatitudeLongitudeGrid) = (λnodes(grid, Center()), φnodes(grid, Center()))
land_matrix(data, ::LatitudeLongitudeGrid)    = data[:, :, 1]

ring_halves(grid) = round(Int, (1 + sqrt(1 + 2 * size(grid, 1))) / 4)

function land_coordinates(grid)
    h = ring_halves(grid)
    return ([360 * (i - 1) / 4h for i in 1:4h], [90 - 90 * j / h for j in 1:2h-1])
end

land_matrix(data, grid) = reshape(data[:, 1, 1], 4 * ring_halves(grid), 2 * ring_halves(grid) - 1)

series = (temperature, salinity, velocity, free_surface, ice_thickness, ice_concentration, sensible_heat, latent_heat)
Nt     = minimum(length(fts.times) for fts in series)
years  = 1980 .+ temperature.times[1:Nt] ./ (365 * 86400)

grid     = temperature.grid
Nx, Ny   = size(grid, 1), size(grid, 2)
area     = [Azᶜᶜᶜ(i, j, 1, grid) for i in 1:Nx, j in 1:Ny]
latitude = φnodes(grid, Center(), Center(), Center())
ocean    = interior(temperature[1], :, :, 1) .!= 0

mean_temperature = [sum(interior(temperature[n], :, :, 1) .* area .* ocean) / sum(area .* ocean) for n in 1:Nt]
northern_extent  = [sum(area .* (interior(ice_concentration[n], :, :, 1) .> 0.15) .* (latitude .> 0)) / 1e12 for n in 1:Nt]
southern_extent  = [sum(area .* (interior(ice_concentration[n], :, :, 1) .> 0.15) .* (latitude .< 0)) / 1e12 for n in 1:Nt]

if !isnothing(land)
    land_grid = land.T.grid
    λˡᵃ, φˡᵃ  = land_coordinates(land_grid)
    Nλ, Nφ    = length(λˡᵃ), length(φˡᵃ)
    longitude = mod.(λnodes(grid, Center(), Center(), Center()), 360)
    cells     = zeros(Nλ, Nφ)
    wet_cells = zeros(Nλ, Nφ)

    # The land cell each ORCA cell falls in
    land_column = zeros(Int, Nx, Ny)
    land_row    = zeros(Int, Nx, Ny)

    for i in 1:Nx, j in 1:Ny
        p = argmin(abs.(mod.(λˡᵃ .- longitude[i, j] .+ 180, 360) .- 180))
        q = argmin(abs.(φˡᵃ .- latitude[i, j]))
        land_column[i, j] = p
        land_row[i, j]    = q
        cells[p, q]      += 1
        wet_cells[p, q]  += ocean[i, j]
    end
    # the bins no ORCA cell falls in are the Antarctic interior, land, and the North Pole, ocean
    on_land   = ifelse.(cells .> 0, wet_cells .<= cells ./ 2, φˡᵃ' .< 0)
    land_area = on_land .* cosd.(φˡᵃ)'

    # The land record of each ocean month, 0 for the months before the run wrote the land
    land_record = [something(findfirst(t -> abs(t - temperature.times[n]) < 1, land.T.times), 0) for n in 1:Nt]
    mean_land_temperature = [land_record[n] == 0 ? NaN :
                             sum(land_matrix(interior(land.T[land_record[n]]), land_grid) .* land_area) / sum(land_area) - land.offset
                             for n in 1:Nt]
end

n      = Observable(Nt)
figure = Figure(size = (2000, 1150))
title  = @lift @sprintf("%s: mean of the month ending at year %.2f (%d of %d months)", name, years[$n], $n - 1, Nt - 1)
Label(figure[0, 1:8], title, fontsize = 20)

ocean_values(fts) = @lift ifelse.(ocean, interior(fts[$n], :, :, 1), NaN)

# The sea surface temperature, and on the ORCA land cells the temperature of the land cell they fall in
surface_temperature = @lift begin
    sea_surface_temperature = ifelse.(ocean, interior(temperature[$n], :, :, 1), NaN)
    if isnothing(land) || land_record[$n] == 0
        sea_surface_temperature
    else
        land_temperature = land_matrix(interior(land.T[land_record[$n]]), land_grid) .- land.offset
        ifelse.(ocean, sea_surface_temperature, [land_temperature[land_column[i, j], land_row[i, j]] for i in 1:Nx, j in 1:Ny])
    end
end

function panel!(figure, position, label, values; colormap, colorrange)
    axis   = Axis(figure[position...]; title = label, width = 380, height = 300)
    plot   = heatmap!(axis, values; colormap, colorrange, nan_color = :lightgray)
    hidedecorations!(axis)
    Colorbar(figure[position[1], position[2] + 1], plot; height = 300)
    return axis
end

axis = panel!(figure, (1, 1), "surface temperature of the ocean and the land (ᵒC)", surface_temperature; colormap = :thermal,
              colorrange = (-30, 32))
contour!(axis, Float64.(ocean); levels = [0.5], color = :black, linewidth = 0.6)
panel!(figure, (1, 3), "sea surface salinity (g kg⁻¹)", ocean_values(salinity); colormap = :haline, colorrange = (30, 38))
panel!(figure, (1, 5), "surface velocity u, along the grid (m s⁻¹)", ocean_values(velocity); colormap = :balance, colorrange = (-1, 1))
panel!(figure, (1, 7), "sea surface height (m)", ocean_values(free_surface); colormap = :balance, colorrange = (-2, 2))
panel!(figure, (2, 1), "sea-ice thickness (m)", ocean_values(ice_thickness); colormap = :ice, colorrange = (0, 5))
panel!(figure, (2, 3), "sea-ice concentration", ocean_values(ice_concentration); colormap = :ice, colorrange = (0, 1))
panel!(figure, (2, 5), "sensible heat flux, upward (W m⁻²)", ocean_values(sensible_heat); colormap = :balance,
       colorrange = (-150, 150))
panel!(figure, (2, 7), "latent heat flux, upward (W m⁻²)", ocean_values(latent_heat); colormap = :balance, colorrange = (-300, 300))

if !isnothing(land)
    function land_panel!(position, label, fts; colormap, colorrange)
        values = @lift land_record[$n] == 0 ? fill(NaN, Nλ, Nφ) :
                       ifelse.(on_land, land_matrix(interior(fts[land_record[$n]]), land_grid), NaN)
        axis   = Axis(figure[position...]; title = label, width = 380, height = 300)
        plot   = heatmap!(axis, λˡᵃ, φˡᵃ, values; colormap, colorrange, nan_color = :lightgray)
        hidedecorations!(axis)
        Colorbar(figure[position[1], position[2] + 1], plot; height = 300)
        return axis
    end

    land_panel!((3, 1), land.label, land.field; land.colormap, land.colorrange)

    with_land = land_record .> 0
    axis      = Axis(figure[3, 3:8]; xlabel = "year", ylabel = "mean land temperature (ᵒC)", height = 300)
    scatterlines!(axis, years[with_land], mean_land_temperature[with_land]; color = :black, markersize = 6)
    xlims!(axis, extrema(years))
    vlines!(axis, @lift(years[$n]); color = :gray)
end

row  = isnothing(land) ? 3 : 4
axis = Axis(figure[row, 1:4]; xlabel = "year", ylabel = "global mean SST (ᵒC)", height = 250)
scatterlines!(axis, years, mean_temperature; color = :black, markersize = 6)
vlines!(axis, @lift(years[$n]); color = :gray)

axis = Axis(figure[row, 5:8]; xlabel = "year", ylabel = "sea-ice extent, ℵ > 0.15 (10⁶ km²)", height = 250)
scatterlines!(axis, years, northern_extent; color = :royalblue, markersize = 6, label = "Northern Hemisphere")
scatterlines!(axis, years, southern_extent; color = :firebrick, markersize = 6, label = "Southern Hemisphere")
vlines!(axis, @lift(years[$n]); color = :gray)
axislegend(axis; position = :lt)

resize_to_layout!(figure)
record(figure, name * "_monthly.mp4", 2:Nt; framerate = 4) do month
    n[] = month
end
save(name * "_monthly.png", figure)

@info @sprintf("%s: %d months, global mean SST %.2f → %.2f ᵒC, extent NH %.1f → %.1f, SH %.1f → %.1f 10⁶ km²", name,
               Nt - 1, mean_temperature[1], mean_temperature[Nt], northern_extent[1], northern_extent[Nt],
               southern_extent[1], southern_extent[Nt])

daily_file = name * "_daily_surface.jld2"

if isfile(daily_file)
    daily = (; T  = FieldTimeSeries(daily_file, "T"),
               h  = FieldTimeSeries(daily_file, "h"),
               ℵ  = FieldTimeSeries(daily_file, "ℵ"),
               Qˢ = FieldTimeSeries(daily_file, "Qˢ"),
               Qˡ = FieldTimeSeries(daily_file, "Qˡ"))

    daily_land_file = name * "_daily_land.jld2"
    daily_land      = isfile(daily_land_file) && !isnothing(land) ? FieldTimeSeries(daily_land_file, "T") : nothing

    Nd    = minimum(length(fts.times) for fts in daily)
    dates = [DateTime(1980) + Second(round(Int, t)) for t in daily.T.times[1:Nd]]
    daily_mean_temperature = [sum(interior(daily.T[d], :, :, 1) .* area .* ocean) / sum(area .* ocean) for d in 1:Nd]

    d            = Observable(1)
    daily_figure = Figure(size = (1500, 1100))
    Label(daily_figure[0, 1:6], @lift(string(name, ": ", Dates.format(dates[$d], "yyyy-mm-dd HH:MM"))), fontsize = 20)

    daily_ocean_values(fts) = @lift ifelse.(ocean, interior(fts[$d], :, :, 1), NaN)

    daily_surface_temperature = @lift begin
        sea_surface_temperature = ifelse.(ocean, interior(daily.T[$d], :, :, 1), NaN)
        if isnothing(daily_land)
            sea_surface_temperature
        else
            land_temperature = land_matrix(interior(daily_land[$d]), land_grid) .- land.offset
            ifelse.(ocean, sea_surface_temperature, [land_temperature[land_column[i, j], land_row[i, j]] for i in 1:Nx, j in 1:Ny])
        end
    end

    axis = panel!(daily_figure, (1, 1), "surface temperature of the ocean and the land (ᵒC)", daily_surface_temperature;
                  colormap = :thermal, colorrange = (-30, 32))
    contour!(axis, Float64.(ocean); levels = [0.5], color = :black, linewidth = 0.6)
    panel!(daily_figure, (1, 3), "sea-ice concentration", daily_ocean_values(daily.ℵ); colormap = :ice, colorrange = (0, 1))
    panel!(daily_figure, (1, 5), "sea-ice thickness (m)", daily_ocean_values(daily.h); colormap = :ice, colorrange = (0, 5))
    panel!(daily_figure, (2, 1), "sensible heat flux, upward (W m⁻²)", daily_ocean_values(daily.Qˢ); colormap = :balance,
           colorrange = (-150, 150))
    panel!(daily_figure, (2, 3), "latent heat flux, upward (W m⁻²)", daily_ocean_values(daily.Qˡ); colormap = :balance,
           colorrange = (-300, 300))

    axis = Axis(daily_figure[2, 5:6]; xlabel = "day", ylabel = "global mean SST (ᵒC)", width = 380, height = 300)
    lines!(axis, 1:Nd, daily_mean_temperature; color = :black)
    vlines!(axis, d; color = :gray)

    resize_to_layout!(daily_figure)
    record(daily_figure, name * "_daily.mp4", 1:Nd; framerate = 8) do day
        d[] = day
    end

    @info @sprintf("%s: %d daily snapshots, global mean SST %.2f → %.2f ᵒC", name, Nd, daily_mean_temperature[1],
                   daily_mean_temperature[Nd])
end
