# streams.py
from unit_registry3 import ureg, Q_

class Stream:
    def __init__(self, name, mass_flow, enthalpy, vapor_fraction, molar_composition):
        self.name = name
        self.mass_flow = Q_(mass_flow, ureg.kg / ureg.s)
        self.enthalpy = Q_(enthalpy, ureg.joule / ureg.kg)
        self.vapor_fraction = vapor_fraction
        self.molar_composition = molar_composition
        self.validate_composition()

    def validate_composition(self, tolerance=1e-9):
        sum_fractions = sum(self.molar_composition.values())
        if not (1.0 - tolerance <= sum_fractions <= 1.0 + tolerance):
            raise ValueError(f"The sum of molar fractions in '{self.name}' is not 1.0")