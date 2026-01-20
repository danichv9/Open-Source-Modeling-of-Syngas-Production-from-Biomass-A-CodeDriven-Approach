# thermodynamics.py
from unit_registry import ureg, Q_

import numpy as np
from scipy.integrate import quad
import pandas as pd

def calculate_combustion_heat(carbon_fixed_basis_dry, hydrogen_fixed_basis_dry, sulfur_dry_basis, oxigen_fixed_basis_dry, nitrogen_fixed_basis_dry, divisor_fixed, sulfur):
    a1 = Q_(151.2, 'dimensionless')
    a2 = Q_(499.77, 'dimensionless')
    a3 = Q_(45.0, 'dimensionless')
    a4 = Q_(-47.7, 'dimensionless')
    a5 = Q_(27.0, 'dimensionless')
    a6 = Q_(-189.0, 'dimensionless')

    heat_combustion_dm_val = (a1 * carbon_fixed_basis_dry.magnitude + a2 * hydrogen_fixed_basis_dry.magnitude +
                            a3 * sulfur_dry_basis.magnitude + a4 * oxigen_fixed_basis_dry.magnitude +
                            a5 * nitrogen_fixed_basis_dry.magnitude) * 1e-2 + a6.magnitude
    heat_combustion_dm = Q_(heat_combustion_dm_val, 'dimensionless')

    combustion_heat_val = divisor_fixed.magnitude * heat_combustion_dm.magnitude + 5400 * sulfur.magnitude
    combustion_heat = Q_(combustion_heat_val, 'dimensionless')
    combustion_heat_Jkg = combustion_heat * Q_(2326, 'joule/kilogram')
    return combustion_heat_Jkg

def calculate_formation_heat(combustion_heat, hydrogen_dry_basis, carbon_dry_basis, sulfur_dry_basis, nitrogen_dry_basis, chlorine_dry_basis):
    formation_heat_val = (-combustion_heat.magnitude - (1.418e6 * hydrogen_dry_basis.magnitude + 3.278e5 * carbon_dry_basis.magnitude +
                                         9.264e4 * sulfur_dry_basis.magnitude - 2.418e4 * nitrogen_dry_basis.magnitude -
                                         1.426e4 * chlorine_dry_basis.magnitude) * 1e-2)
    formation_heat = Q_(formation_heat_val, 'dimensionless')
    formation_heat_Jkg = formation_heat * Q_(2326, 'joule/kilogram')
    return formation_heat_Jkg

def calculate_heat_capacity(water_dry_basis, fixed_carbon_dry_basis, volatile_dry_basis, ash_dry_basis, temperature_in):
    a_water1 = Q_(1.0, 'dimensionless')
    a_carbon_fijo1 = Q_(0.165, 'dimensionless')
    a_carbon_fijo2 = Q_(6.8e-4, '1/kelvin')
    a_carbon_fijo3 = Q_(-4.2e-7, '1/kelvin^2')
    a_volatille_matter1 = Q_(0.395, 'dimensionless')
    a_volatille_matter2 = Q_(8.1e-4, '1/kelvin')
    a_ash1 = Q_(0.18, 'dimensionless')
    a_ash2 = Q_(1.4e-4, '1/kelvin')

    t_Celsius = temperature_in.to('celsius')
    t_Kelvin = temperature_in # Already in Kelvin

    cp_water = a_water1 * ureg('dimensionless') # Ensure dimensionless
    cp_carbon_fix = a_carbon_fijo1 + a_carbon_fijo2 * t_Kelvin + a_carbon_fijo3 * t_Kelvin**2
    cp_volatille_matter = a_volatille_matter1 + a_volatille_matter2 * t_Kelvin
    cp_ash = a_ash1 + a_ash2 * t_Kelvin

    heat_capacity_val = (water_dry_basis.magnitude * cp_water.magnitude + fixed_carbon_dry_basis.magnitude * cp_carbon_fix.magnitude +
                        volatile_dry_basis.magnitude * cp_volatille_matter.magnitude + ash_dry_basis.magnitude * cp_ash.magnitude)
    heat_capacity = Q_(heat_capacity_val, 'dimensionless')
    heat_capacity_Jkg = heat_capacity * Q_(4184, 'joule/(kilogram*kelvin)')
    return heat_capacity_Jkg

def calculate_enthalpy_stream(formation_heat_Jkg, heat_capacity_Jkg, temperature_in):
    t_Celsius = temperature_in.to('celsius')
    return formation_heat_Jkg + heat_capacity_Jkg * (t_Celsius - Q_(20, 'celsius'))

def load_cp_data(excel_path: str):
    df = pd.read_excel(excel_path)
    return df.iloc[:, 0].values, df.iloc[:, 1].values

def adjust_cp(T, Cp, degree=3):
    return np.poly1d(np.polyfit(T, Cp, degree))

def calculate_enthalpy_solid(cp_func, temperature):
    entalpia, _ = quad(cp_func, 298.15, temperature)
    return Q_(entalpia, 'joule/mole')

def convert_to_j_kg(enthalpy_jmol):
    molar_mass_carbon = Q_(12.01e-3, 'kilogram/mole')
    return enthalpy_jmol / molar_mass_carbon

import pyromat as pm

def calculate_enthalpy_conventional(mass_fractions, temperature_out):
    species_ids = {
        'H2': 'ig.H2',
        'O2': 'ig.O2',
        'N2': 'ig.N2',
        'S': 'ig.S',
        'Cl': 'ig.Cl2',
        'H2O': 'ig.H2O'
    }
    T_ref = Q_(298.15, 'kelvin')
    T_target = temperature_out
    h_total_mixture = Q_(0, 'joule/kilogram')
    for name, sp_id in species_ids.items():
        sp = pm.get(sp_id)
        h_ref_val = sp.h(T_ref.magnitude).item() * 1000
        h_ref = Q_(h_ref_val, 'joule/kilogram')
        h_target_val = sp.h(T_target.magnitude).item() * 1000
        h_target = Q_(h_target_val, 'joule/kilogram')
        delta_h = h_target - h_ref
        if name in ['H2', 'O2', 'N', 'S', 'Cl']:
            h_f_std = Q_(0.0, 'joule/kilogram')
        elif name == 'H2O':
            M_H2O = Q_(18.015, 'gram/mole').to('kilogram/mole')
            h_f_std = Q_((-241.8 * 1e3), 'joule/mole') / M_H2O
        h_total_i = h_f_std + delta_h
        y_i = mass_fractions[name]
        contrib = y_i * h_total_i
        h_total_mixture += contrib
    return h_total_mixture

def calculate_enthalpy_nc_ash(temperature_out):
    a_ash1 = Q_(0.18, 'dimensionless')
    a_ash2 = Q_(1.4e-4, '1/kelvin')
    t_C_out = temperature_out.to('celsius')
    cp_ash_only_val = a_ash1.magnitude + a_ash2.magnitude * t_C_out.magnitude
    cp_ash_only = Q_(cp_ash_only_val, 'dimensionless')
    cp_ash_JkgK = cp_ash_only * Q_(4184, 'joule/(kilogram*kelvin)')
    heat_formation_ash_Jkg = Q_(-803751, 'joule/kilogram')
    fraction_ash_nc = Q_(1.0, 'dimensionless')
    return heat_formation_ash_Jkg + fraction_ash_nc * cp_ash_JkgK * (t_C_out - Q_(20, 'celsius'))
            