# stream_class2.py
from unit_registry2 import ureg, Q_

class Stream:
    def __init__(self, name, mass_flow: Q_, temperature: Q_, pressure: Q_ = None, composition: dict = None, enthalpy: Q_ = None, density: Q_ = None):
        self.name = name
        self.mass_flow = mass_flow.to('kilogram/second')
        self.temperature = temperature.to('kelvin')
        self.pressure = pressure.to('pascal') if pressure is not None else None
        self.composition = composition  # e.g., molar fractions (sin unidades)
        self.enthalpy = enthalpy.to('joule/kilogram') if enthalpy is not None else None
        self.density = density.to('kilogram/meter**3') if density is not None else None

    def __str__(self):
        return (f"Stream: {self.name}, Mass Flow: {self.mass_flow:.4g}, "
                f"Temperature: {self.temperature:.2f}, "
                f"Pressure: {self.pressure:.4g if self.pressure else 'N/A'}, "
                f"Enthalpy: {self.enthalpy:.4g if self.enthalpy else 'N/A'}, "
                f"Density: {self.density:.4g if self.density else 'N/A'}")