# properties2.py
from imports import pm
from unit_registry2 import ureg, Q_
from CoolProp.CoolProp import PropsSI

def get_density_dry_air(temperature: Q_, y_n2=0.79, y_o2=0.21) -> Q_:
    """Calculates the density of dry air using pyromat with units."""
    n2 = pm.get('ig.N2')
    o2 = pm.get('ig.O2')
    rho_n2_no_units = n2.d(temperature.to('kelvin').magnitude)[0]
    rho_n2 = Q_(rho_n2_no_units, 'kilogram/meter**3')
    rho_o2_no_units = o2.d(temperature.to('kelvin').magnitude)[0]
    rho_o2 = Q_(rho_o2_no_units, 'kilogram/meter**3')
    return 1 / (y_n2 / rho_n2 + y_o2 / rho_o2)

def get_density_steam(temperature: Q_, pressure: Q_) -> Q_:
    """Calculates the density of steam using CoolProp with units."""
    rho_steam_no_units = PropsSI('D', 'T', temperature.to('kelvin').magnitude, 'P', pressure.to('pascal').magnitude, 'Water')
    return Q_(rho_steam_no_units, 'kilogram/meter**3')

def calculate_mixture_density(mass_air: Q_, density_air: Q_, mass_steam: Q_, density_steam: Q_) -> Q_:
    """Calculates the density of the mixture assuming ideal mixing of volumes with units."""
    total_mass = mass_air + mass_steam
    total_volume = mass_air / density_air + mass_steam / density_steam if density_air.magnitude > 0 and density_steam.magnitude > 0 else Q_(0, 'meter**3')
    mixture_density = total_mass / total_volume if total_volume.magnitude > 0 else Q_(0, 'kilogram/meter**3')
    return mixture_density