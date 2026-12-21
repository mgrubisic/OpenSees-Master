"""OpenSeesPy iz forka mgrubisic/OpenSees-Master.

Dokumentacija: https://opensees.grit.hr

Uporaba:
    import openseespy.opensees as ops
    from openseespy.units.kN_m import m, cm, mm, kN, MPa, GPa, t, s, g
    from openseespy.solvers import (
        analyze_load_control,
        analyze_displacement_control,
        analyze_transient,
        analyze_arc_length,
    )
"""
from . import solvers, units
try:  # datoteku stvara setup.py pri izradi wheela
    from ._build_info import (VERSION as __version__, BUILD_DATE as __build_date__,
                              DOCS_URL as __docs_url__)
except ImportError:
    __version__ = "0.0.0.dev0"
    __build_date__ = "unknown"
    __docs_url__ = "https://opensees.grit.hr"
