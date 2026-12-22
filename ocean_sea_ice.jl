# The ocean and the sea ice of NumericalEarth's examples/one_degree_simulation.jl, without its OMIP forcing (the
# JRA55 rivers and the surface salinity restoring). The ocean starts from the EN4 analysis at `start_date`; the sea ice
# from the ERA5 concentration at `start_date` and the thickness of the earliest GLORYS state, January 1993.

using Oceananigans.TurbulenceClosures: IsopycnalSkewSymmetricDiffusivity
using Oceananigans.TurbulenceClosures.TKEBasedVerticalDiffusivities: CATKEMixingLength
using Oceananigans.Operators: Az
using Oceananigans.OutputReaders: Cyclical
using NumericalEarth.DataWrangling: SeaWiFSMonthly, NearestNeighborInpainting
using ClimaSeaIce: IncrementalRemapping, ConductiveFlux, UniformThicknessDistribution

z = ReferenceToStretchedDiscretization(extent = 5500,
                                       constant_spacing = 1.5,
                                       constant_spacing_extent = 1.5,
                                       maximum_spacing = 100,
                                       stretching = LinearStretching(0.0749),
                                       rounding_digits = 4,
                                       mutable = true)

ocean_grid = ORCAGrid(arch; dataset = ORCAOne(), Nz = 100, z, halo = (8, 8, 8), major_basins = 1)

vertical_mixing = CATKEVerticalDiffusivity(VerticallyImplicitTimeDiscretization();
                                           mixing_length = CATKEMixingLength(Cᵇ = 0.01),
                                           maximum_viscosity = 3,
                                           maximum_tracer_diffusivity = 3,
                                           maximum_tke_diffusivity = 3,
                                           negative_tke_damping_time_scale = 10)

background_mixing = VerticalScalarDiffusivity(κ = 1e-5, ν = 3e-5)
eddy_closure      = IsopycnalSkewSymmetricDiffusivity(κ_skew = 500, κ_symmetric = 800)

@inline biharmonic_viscosity(i, j, k, grid, ℓx, ℓy, ℓz, clock, fields, λ) = Az(i, j, k, grid, ℓx, ℓy, ℓz)^2 / λ

horizontal_viscosity = HorizontalScalarBiharmonicDiffusivity(ν = biharmonic_viscosity,
                                                             discrete_form = true,
                                                             parameters = 50days)

chlorophyll_metadata = Metadata(:chlorophyll; dataset = SeaWiFSMonthly(), dates = (DateTime(2000, 1, 1), DateTime(2000, 12, 1)))
chlorophyll          = FieldTimeSeries(chlorophyll_metadata, ocean_grid; time_indexing = Cyclical(365days))

time_discretization = AdaptiveVerticallyImplicitDiscretization(cfl = 1)

ocean = ocean_simulation(ocean_grid;
                         momentum_advection = WENOVectorInvariant(order = 5; time_discretization),
                         tracer_advection   = WENO(order = 7; time_discretization),
                         free_surface       = SplitExplicitFreeSurface(ocean_grid; substeps = 300),
                         radiative_forcing  = TwoColorRadiation(ocean_grid; chlorophyll),
                         reference_density  = 1026,
                         closure            = (vertical_mixing, eddy_closure, horizontal_viscosity, background_mixing))

itd_shape = UniformThicknessDistribution(categories = 4)

sea_ice = sea_ice_simulation(ocean_grid, ocean;
                             internal_heat_flux  = ConductiveFlux(; conductivity = 2, itd_shape),
                             snow_thermodynamics = NumericalEarth.SeaIces.default_snow_thermodynamics(ocean_grid; itd_shape),
                             advection           = IncrementalRemapping())

Oceananigans.set!(ocean.model, MetadataSet((:temperature, :salinity); dataset = EN4Monthly(), date = start_date))
# A sea-ice value missing from the data is ice-free: zero passes of the inpainting set it to zero
Oceananigans.set!(sea_ice.model.ice_thickness, Metadatum(:sea_ice_thickness; dataset = GLORYSMonthly(), date = DateTime(1993, 1, 1));
                  inpainting = NearestNeighborInpainting(0))
Oceananigans.set!(sea_ice.model.ice_concentration, Metadatum(:sea_ice_concentration; dataset = ERA5HourlySingleLevel(), date = start_date);
                  inpainting = NearestNeighborInpainting(0))
