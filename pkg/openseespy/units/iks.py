"""US inch-kip-second base unit system: kip, in, s (stress: ksi)."""
from .units import export_system_to_globals

__all__ = export_system_to_globals("iks", globals())
