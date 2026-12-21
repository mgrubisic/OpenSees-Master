"""Eurocode structural engineering alias of ``kN_m``: kN, m, s (mass: tonne, stress: kPa)."""
from .units import export_system_to_globals

__all__ = export_system_to_globals("eurocode", globals())
