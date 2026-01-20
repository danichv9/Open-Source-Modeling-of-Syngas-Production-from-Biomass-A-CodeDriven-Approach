# properties3.py
import pyromat as pm
from unit_registry3 import ureg, Q_  # Importa ureg y Q_ aquí

pm.config.update({
    'unit_temperature': 'K',
    'unit_energy': 'J',
    'unit_mass': 'kg'
})

R_gas = Q_(8.314, ureg.kilojoule / ureg.kmol / ureg.kelvin)
T_reactor = Q_(1523.15, ureg.kelvin)  # 🔥 Temperatura fija
species = {sp: pm.get(f'ig.{sp}') for sp in ['H2', 'N2', 'H2O', 'O2', 'S', 'CO', 'CO2', 'CH4', 'C']}
kinetic_params = {
    "r1":  {"A": 3.7e10,  "Ea": 1.5e5},
    "r2":  {"A": 1.58e12, "Ea": 2.02e5},
    "r3":  {"A": 1.08e7,   "Ea": 1.08e4},
    "r4":  {"A": 1.78e7,   "Ea": 1.8e5},
    "r7":  {"A": 8e-3,     "Ea": 4.99e4},
    "r8":  {"A": 45000,    "Ea": 1.69e5},
    "r9":  {"A": 1e-4,     "Ea": 1.0363e5},
    "r10": {"A": 1.35e5,   "Ea": 1.024e5},
    "r11": {"A": 1.2e10,   "Ea": 3.18e5},
    "r12": {"A": 0.65e12,  "Ea": 1.25e5},
}
reactor_species = ['CO', 'CO2', 'H2', 'H2O', 'CH4', 'O2', 'N2', 'S', 'C']