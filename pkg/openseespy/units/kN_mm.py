"""Metric millimeter-kilonewton base unit system: kN, mm, s (mass: 1000 t, stress: GPa)."""
from .units import export_system_to_globals

__all__ = export_system_to_globals("kN_mm", globals())
