# The enthalpy that sea spray carries from the ocean to the atmosphere, after Andreas, Mahrt & Vickers (2015, QJRMS 141,
# 642–654, Appendix Eqs A3–A4), added to the sensible heat flux of an atmosphere–ocean formulation:
#
#     Qˢᵖ = ρʷ cʷ (Tˢ - Tᵉᑫ) Vᵉⁿ(u★),    Vᵉⁿ = 6.84 × 10⁻⁸ m s⁻¹ for u★ ≤ 0.1435 m s⁻¹, 1.80 × 10⁻⁵ u★^2.87 above,
#
# where Tˢ is the sea surface temperature, u★ the friction velocity of the interfacial fluxes, and Tᵉᑫ the equilibrium
# temperature of a 100 μm spray droplet: the temperature at which the heat the droplet conducts from the air balances the
# heat its evaporation takes, with the saturation specific humidity the formulation gives the sea surface.

using Adapt
using NumericalEarth.EarthSystemModels: EarthSystemModels
using NumericalEarth.EarthSystemModels.InterfaceComputations: InterfaceComputations, AtmosphericThermodynamics,
                                                              surface_specific_humidity, specific_humidity_formulation,
                                                              convert_to_kelvin

struct SeaSprayFluxes{F}
    interface :: F
end

Adapt.@adapt_structure SeaSprayFluxes

Base.summary(f::SeaSprayFluxes) = string("SeaSprayFluxes of ", summary(f.interface))

InterfaceComputations.interface_inputs(f::SeaSprayFluxes)     = InterfaceComputations.interface_inputs(f.interface)
InterfaceComputations.interface_outputs(f::SeaSprayFluxes)    = InterfaceComputations.interface_outputs(f.interface)
InterfaceComputations.interface_flux_names(f::SeaSprayFluxes) = InterfaceComputations.interface_flux_names(f.interface)
InterfaceComputations.radiates(f::SeaSprayFluxes)             = InterfaceComputations.radiates(f.interface)
InterfaceComputations.derived_state(f::SeaSprayFluxes, ocean) = InterfaceComputations.derived_state(f.interface, ocean)
InterfaceComputations.validate_formulation(f::SeaSprayFluxes, roles, grid) =
    InterfaceComputations.validate_formulation(f.interface, roles, grid)

@inline InterfaceComputations.local_interface_formulation(f::SeaSprayFluxes, i, j, grid, time) =
    SeaSprayFluxes(InterfaceComputations.local_interface_formulation(f.interface, i, j, grid, time))

@inline spray_enthalpy_velocity(u★) = ifelse(u★ ≤ 0.1435, 6.84e-8, 1.80e-5 * u★^2.87)

# Thermal conductivity of air [W m⁻¹ K⁻¹] and diffusivity of water vapor in air [m² s⁻¹] (Pruppacher & Klett, 1997)
@inline air_conductivity(T) = 0.02411 * (1 + 3.309e-3 * (T - 273.15) - 1.441e-6 * (T - 273.15)^2)
@inline vapor_diffusivity(T, p) = 2.11e-5 * (T / 273.15)^1.94 * (101325 / p)

# Newton iterations on k (Tᵃᵗ - T) = ℒ D ρᵃᵗ (qˢ(T) - qᵃᵗ), with the Clausius–Clapeyron slope of qˢ
@inline function droplet_equilibrium_temperature(humidity, ℂᵃᵗ, Tᵃᵗ, qᵃᵗ, p, S)
    ρᵃᵗ = AtmosphericThermodynamics.air_density(ℂᵃᵗ, Tᵃᵗ, p, qᵃᵗ)
    ℒ   = AtmosphericThermodynamics.latent_heat_vapor(ℂᵃᵗ, Tᵃᵗ)
    Rᵛ  = AtmosphericThermodynamics.Parameters.R_v(ℂᵃᵗ)
    A   = ℒ * vapor_diffusivity(Tᵃᵗ, p) * ρᵃᵗ / air_conductivity(Tᵃᵗ)
    T   = Tᵃᵗ
    for _ in 1:5
        qˢ = surface_specific_humidity(humidity, ℂᵃᵗ, p, T, S)
        T -= (T - Tᵃᵗ + A * (qˢ - qᵃᵗ)) / (1 + A * qˢ * ℒ / (Rᵛ * T^2))
    end
    return T
end

@inline function InterfaceComputations.interface_fluxes(f::SeaSprayFluxes, inputs, previous, point, Δt)
    fluxes = InterfaceComputations.interface_fluxes(f.interface, inputs, previous, point, Δt)

    atmosphere = inputs.upper
    ocean      = inputs.lower
    humidity   = specific_humidity_formulation(f.interface.interface_state)

    Tˢ  = convert_to_kelvin(ocean.temperature_units, ocean.temperature)
    Tᵉᑫ = droplet_equilibrium_temperature(humidity, atmosphere.thermodynamics_parameters, atmosphere.temperature,
                                          atmosphere.specific_humidity, atmosphere.pressure, ocean.salinity)
    Qˢᵖ = ocean.reference_density * ocean.heat_capacity * (Tˢ - Tᵉᑫ) * spray_enthalpy_velocity(fluxes.friction_velocity)

    return merge(fluxes, (; sensible_heat = fluxes.sensible_heat + Qˢᵖ))
end

sea_spray_interfaces(atmosphere, ocean) =
    (; atmosphere_ocean = SeaSprayFluxes(EarthSystemModels.default_formulation(Val(:atmosphere_ocean), atmosphere, ocean)))
