"""Eurocode continuum / STKO / Abaqus base unit system: N, mm, s (mass: tonne, stress: MPa)."""
from .units import export_system_to_globals

__all__ = export_system_to_globals("N_mm", globals())
