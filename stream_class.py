# stream_class.py
from unit_registry import ureg, Q_

class Stream:
    def __init__(self, name, mass_flow, enthalpy, vapor_fraction, molar_composition):
        self.name = name
        self.mass_flow = Q_(mass_flow, 'kg/second')
        self.enthalpy = Q_(enthalpy, 'joule/kilogram')
        self.vapor_fraction = Q_(vapor_fraction, 'dimensionless')
        self.molar_composition = {comp: Q_(amount, 'dimensionless') for comp, amount in molar_composition.items()}