"""European RC / geotechnical base unit system: kN, cm, s (mass: 100 t, stress: kN/cm^2 = 10 MPa)."""
from .units import export_system_to_globals

__all__ = export_system_to_globals("kN_cm", globals())
