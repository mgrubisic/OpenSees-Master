"""US inch-pound-second base unit system: lbf, in, s (stress: psi)."""
from .units import export_system_to_globals

__all__ = export_system_to_globals("ips", globals())
