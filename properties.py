# properties.py
from unit_registry import ureg, Q_

import numpy as np

def dcoaligt_density(w_H_df, w_A_df, w_S_df):
    """
    Calculates the density of dry coal (DCOALIGT) in kg/m3 from elemental and proximate analysis.
    """
    # Coefficients of the DCOALIGT (DENIGT) model
    a1 = Q_(0.4397, 'dimensionless')
    a2 = Q_(0.1223, 'dimensionless')
    a3 = Q_(-0.01715, 'dimensionless')
    a4 = Q_(0.001077, 'dimensionless')

    # Step 1: Calculate W_H_dm
    num = w_H_df - Q_(0.013, 'dimensionless') * w_A_df + Q_(0.02, 'dimensionless') * w_S_df
    den = 1 - Q_(1.13, 'dimensionless') * w_A_df - Q_(0.475, 'dimensionless') * w_S_df
    W_H_dm = 100 * (num / den) * ureg('dimensionless')

    # Step 2: Calculate rho_dm (moisture-free density) [g/cm3]
    rho_dm_val = 1 / (a1.magnitude + a2.magnitude * W_H_dm.magnitude + a3.magnitude * W_H_dm.magnitude**2 + a4.magnitude * W_H_dm.magnitude**3)
    rho_dm = Q_(rho_dm_val, 'gram/centimeter^3')

   # Step 3: Calculate rho (total dry density) [g/cm3]
    denom_val = rho_dm.magnitude * (Q_(0.42, 'dimensionless') * w_A_df - Q_(0.15, 'dimensionless') * w_S_df).magnitude + 1 - Q_(1.13, 'dimensionless') * w_A_df - Q_(0.5475, 'dimensionless') * w_S_df
    rho = rho_dm / denom_val

    # Convert from g/cm3 to kg/m3
    return rho_dm.to('kilogram/meter^3'), rho.to('kilogram/meter^3')

def calculate_mixed_density(molar_fractions, molecular_weights, temperature, pressure):
    R = Q_(8.314, 'joule/(mole*kelvin)')
    P = pressure.to('pascal')
    M_average = Q_(0, 'kilogram/mole')
    for elem, fraction in molar_fractions.items():
        M_average += fraction * molecular_weights[elem].to('kilogram/mole')
    return (P * M_average) / (R * temperature)