# thermodynamics3.py
import numpy as np
from unit_registry3 import ureg, Q_
from properties3 import R_gas, T_reactor, species

def calculate_molar_flow(composition, mass_flow):
    MW_avg = sum(Q_(species[sp].mw(), ureg.g / ureg.mol) * x for sp, x in composition.items())
    n_total = mass_flow / MW_avg.to(ureg.kg / ureg.mol)
    return n_total, {sp: x * n_total for sp, x in composition.items()}

def rate(A, Ea, concs):
    Ea_q = Q_(Ea, ureg.kilojoule / ureg.kmol)
    k = A * np.exp(-Ea_q / (R_gas * T_reactor)).magnitude
    return k * np.prod([max(c, 1e-10)**p for c, p in concs])