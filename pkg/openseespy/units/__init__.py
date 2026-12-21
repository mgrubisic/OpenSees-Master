"""OpenSeesPy dimensional unit systems (SI, Eurocode EU/HR bases, and US/Xara systems).

Recommended Eurocode / European imports::

    from openseespy.units.kN_m import m, cm, mm, kN, MPa, GPa, kNm, t, kg, s, g
    from openseespy.units.N_mm import m, mm, N, kN, MPa, GPa, t, kg_m3, s, g
    from openseespy.units.si   import m, mm, N, kN, Pa, MPa, GPa, kg, s, g

Or load dynamically::

    from openseespy.units import get_system, list_systems, spacing, convert
    u = get_system("kN_m")
    E = 33.0 * u.GPa
"""
from .units import (
    Dimension,
    SpacedDimensions,
    UnitSystem,
    STANDARD_GRAVITY_SI,
    convert,
    get_system,
    list_systems,
    spacing,
)

# Re-export system submodules for convenient attribute access:
#   import openseespy.units as units
#   E = 30 * units.N_mm.GPa
from . import (
    si,
    mks,
    kN_m,
    eurocode,
    N_mm,
    kN_mm,
    kN_cm,
    MN_m,
    cgs,
    english,
    fps,
    ips,
    fks,
    iks,
    fas,
    ias,
)

__all__ = [
    "Dimension",
    "SpacedDimensions",
    "UnitSystem",
    "STANDARD_GRAVITY_SI",
    "convert",
    "get_system",
    "list_systems",
    "spacing",
    # Unit system submodules
    "si",
    "mks",
    "kN_m",
    "eurocode",
    "N_mm",
    "kN_mm",
    "kN_cm",
    "MN_m",
    "cgs",
    "english",
    "fps",
    "ips",
    "fks",
    "iks",
    "fas",
    "ias",
]
