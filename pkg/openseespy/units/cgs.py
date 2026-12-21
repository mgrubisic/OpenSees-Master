"""CGS base unit system: dyn, cm, s (mass: g, stress: Ba)."""
from .units import export_system_to_globals

__all__ = export_system_to_globals("cgs", globals())
