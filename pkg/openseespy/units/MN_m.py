"""Large civil / bridge / dam base unit system: MN, m, s (mass: 1000 t, stress: MPa)."""
from .units import export_system_to_globals

__all__ = export_system_to_globals("MN_m", globals())
