"""MKS (SI) base unit system: N, m, s (mass: kg, stress: Pa)."""
from .units import export_system_to_globals

__all__ = export_system_to_globals("mks", globals())
