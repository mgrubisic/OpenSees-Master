"""US foot-kip-second base unit system: kip, ft, s (stress: ksf)."""
from .units import export_system_to_globals

__all__ = export_system_to_globals("fks", globals())
