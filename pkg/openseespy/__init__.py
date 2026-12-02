"""OpenSeesPy iz forka mgrubisic/OpenSees-Master.

Dokumentacija: https://opensees.grit.hr

Uporaba:
    import openseespy.opensees as ops
"""
__version__ = "3.8.5"

try:  # datoteku stvara setup.py pri izradi wheela
    from ._build_info import BUILD_DATE as __build_date__, DOCS_URL as __docs_url__
except ImportError:
    __build_date__ = "unknown"
    __docs_url__ = "https://opensees.grit.hr"
