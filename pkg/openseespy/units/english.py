"""US foot-pound-second base unit system (alias of ``fps``): lbf, ft, s (mass: slug, stress: psf)."""
from .units import export_system_to_globals

__all__ = export_system_to_globals("english", globals())
