"""Eurocode structural engineering base unit system: kN, m, s (mass: tonne, stress: kPa)."""
from .units import export_system_to_globals

__all__ = export_system_to_globals("kN_m", globals())
