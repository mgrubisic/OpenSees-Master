"""Izrada wheela openseespy-grit.

- Wheel dobiva oznaku platforme (cp3XX-cp3XX-<plat>), a ne py3-none-any,
  jer paket sadrži unaprijed kompilirani modul opensees.pyd / opensees.so.
- Verzija dolazi iz varijable OPENSEESPY_VERSION (CI je izvodi iz oznake
  v<verzija>, a za ručna pokretanja <zadnja oznaka>.dev<broj>); bez nje
  je 0.0.0.dev0.
- Datum builda dolazi iz varijable OPENSEESPY_BUILD_DATE (CI je zadaje
  jednom za cijeli run); bez nje se uzima današnji datum (UTC).
- OPS_VERSION čita se iz ../SRC/OPS_Globals.h (oznaka @OPS_VERSION@).
- Verzija i datum upisuju se u README (oznake @VERSION@ i @BUILD_DATE@),
  datum i u kratki opis, a oboje u openseespy/_build_info.py.
"""
import datetime
import os
import pathlib
import re

from setuptools import setup
from setuptools.dist import Distribution

HERE = pathlib.Path(__file__).resolve().parent
DOCS_URL = "https://opensees.grit.hr"
VERSION = os.environ.get("OPENSEESPY_VERSION") or "0.0.0.dev0"
HEADER = HERE.parent / "SRC" / "OPS_Globals.h"
_m = re.search(r'#define\s+OPS_VERSION\s+"([^"]+)"', HEADER.read_text(encoding="utf-8")) if HEADER.exists() else None
OPS_VERSION = _m.group(1) if _m else "unknown"
BUILD_DATE = (os.environ.get("OPENSEESPY_BUILD_DATE")
              or datetime.datetime.now(datetime.timezone.utc).date().isoformat())


class BinaryDistribution(Distribution):
    def has_ext_modules(self):
        return True


(HERE / "openseespy" / "_build_info.py").write_text(
    f'VERSION = "{VERSION}"\nBUILD_DATE = "{BUILD_DATE}"\nDOCS_URL = "{DOCS_URL}"\n',
    encoding="utf-8")

readme = ((HERE / "README.md").read_text(encoding="utf-8")
          .replace("@BUILD_DATE@", BUILD_DATE).replace("@VERSION@", VERSION)
          .replace("@OPS_VERSION@", OPS_VERSION))

setup(
    distclass=BinaryDistribution,
    version=VERSION,
    description=f"OpenSeesPy (OPS_VERSION {OPS_VERSION}), build {BUILD_DATE}. Documentation: {DOCS_URL}",
    long_description=readme,
    long_description_content_type="text/markdown",
)
