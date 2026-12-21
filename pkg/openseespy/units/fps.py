"""US foot-pound-second base unit system: lbf, ft, s (mass: slug, stress: psf)."""
from .units import export_system_to_globals

__all__ = export_system_to_globals("fps", globals())
