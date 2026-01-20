# thermodynamics2.py
from imports import pm, fsolve  # Asegúrate de importar fsolve aquí
from unit_registry2 import ureg, Q_
from CoolProp.CoolProp import PropsSI

# ---------------------------
# CONSTANTS (ASPEN REFERENCE) - Ahora con unidades
# ---------------------------
T_REF_ASPEN = Q_(298.15, 'kelvin')
H_REF_AIR_ASPEN = Q_(-281.755, 'joule/kilogram')
H_REF_STEAM_ASPEN = Q_(-1.5972e7, 'joule/kilogram')
P_REF_SI = Q_(101325, 'pascal')  # Presión de referencia en SI

def get_enthalpy_dry_air(temperature: Q_, t_ref=T_REF_ASPEN, h_ref=H_REF_AIR_ASPEN, y_n2=0.79, y_o2=0.21) -> Q_:
    """Calculates the enthalpy of dry air using pyromat with units."""
    n2 = pm.get('ig.N2')
    o2 = pm.get('ig.O2')
    mw_n2 = n2.mw() / 1000 * ureg.kilogram / ureg.mol
    mw_o2 = o2.mw() / 1000 * ureg.kilogram / ureg.mol
    mw_air = (y_n2 * mw_n2 + y_o2 * mw_o2).to('kilogram/mol')
    h_t_no_units = (y_n2 * n2.h(temperature.to('kelvin').magnitude)[0] * mw_n2 +
                     y_o2 * o2.h(temperature.to('kelvin').magnitude)[0] * mw_o2) / mw_air
    h_t = Q_(h_t_no_units.magnitude, 'joule/kilogram')

    h_tref_no_units = (y_n2 * n2.h(t_ref.to('kelvin').magnitude)[0] * mw_n2 +
                       y_o2 * o2.h(t_ref.to('kelvin').magnitude)[0] * mw_o2) / mw_air
    h_tref = Q_(h_tref_no_units.magnitude, 'joule/kilogram')

    delta_h = h_t - h_tref
    return h_ref + delta_h

def get_enthalpy_steam(temperature: Q_, pressure: Q_ = P_REF_SI, t_ref=T_REF_ASPEN, h_ref=H_REF_STEAM_ASPEN) -> Q_:
    """Calculates the enthalpy of steam using CoolProp with units."""
    h_steam_no_units = PropsSI('H', 'T', temperature.to('kelvin').magnitude, 'P', pressure.to('pascal').magnitude, 'Water')
    h_steam = Q_(h_steam_no_units, 'joule/kilogram')
    h_liq_ref_no_units = PropsSI('H', 'T', t_ref.to('kelvin').magnitude, 'Q', 0, 'Water')
    h_liq_ref = Q_(h_liq_ref_no_units, 'joule/kilogram')
    delta_h = h_steam - h_liq_ref
    return h_ref + delta_h

def find_mixture_temperature(mass_air: Q_, mass_steam: Q_, target_enthalpy: Q_, pressure: Q_ = P_REF_SI) -> Q_:
    """Finds the temperature of the mixture by energy balance using fsolve with units."""
    def energy_balance(temperature_kelvin):
        temperature = Q_(temperature_kelvin, 'kelvin')
        h_air = get_enthalpy_dry_air(temperature)
        h_steam = get_enthalpy_steam(temperature, pressure)
        h_mix_calculated = (mass_air * h_air + mass_steam * h_steam) / (mass_air + mass_steam)
        return (h_mix_calculated - target_enthalpy).to('joule/kilogram').magnitude

    initial_guess = Q_(900, 'kelvin').magnitude
    temperature_mix_kelvin = fsolve(energy_balance, initial_guess)[0]
    return Q_(temperature_mix_kelvin, 'kelvin')

def calculate_mixture_enthalpy(mass_air: Q_, enthalpy_air: Q_, mass_steam: Q_, enthalpy_steam: Q_) -> tuple[Q_, Q_, Q_]:
    """Calculates the total enthalpy and specific enthalpy of the mixture with units."""
    total_mass = mass_air + mass_steam
    total_enthalpy = mass_air * enthalpy_air + mass_steam * enthalpy_steam
    specific_enthalpy = total_enthalpy / total_mass if total_mass.magnitude > 0 else Q_(0, 'joule/kilogram')
    return specific_enthalpy, total_enthalpy, total_mass

def calculate_molar_fractions(mass_air: Q_, mass_steam: Q_) -> dict[str, float]:
    """Calcula las fracciones molares de los componentes en la mezcla."""
    mw_h2o = Q_(18.01528e-3, 'kilogram/mol')
    mw_n2 = Q_(pm.get('ig.N2').mw() / 1000, 'kilogram/mol')
    mw_o2 = Q_(pm.get('ig.O2').mw() / 1000, 'kilogram/mol')
    mw_air = (0.79 * mw_n2 + 0.21 * mw_o2).to('kilogram/mol')

   
    n_steam_seg = (mass_steam / mw_h2o).to('mol/second')  
    n_air_seg = (mass_air / mw_air).to('mol/second')
    
    n_steam = n_steam_seg.magnitude  # Tomamos la magnitud (en mol/seg)
    n_air = n_air_seg.magnitude
    
    n_n2 = n_air * 0.79
    n_o2 = n_air * 0.21
    n_total = n_steam + n_n2 + n_o2

    y_h2o = n_steam / n_total if n_total > 0 else 0.0
    y_n2 = n_n2 / n_total if n_total > 0 else 0.0
    y_o2 = n_o2 / n_total if n_total > 0 else 0.0

    return {"H2O": y_h2o, "N2": y_n2, "O2": y_o2}
            