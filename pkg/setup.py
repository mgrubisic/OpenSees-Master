"""Izrada wheela openseespy-grit.

- Wheel dobiva oznaku platforme (cp3XX-cp3XX-<plat>), a ne py3-none-any,
  jer paket sadrži unaprijed kompilirani modul opensees.pyd / opensees.so.
- Datum builda dolazi iz varijable okruženja OPENSEESPY_BUILD_DATE (CI je
  zadaje jednom za cijeli run); bez nje se uzima današnji datum (UTC).
  Datum se upisuje u kratki opis, u README (oznaka @BUILD_DATE@) i u
  openseespy/_build_info.py.
"""
import datetime
import os
import pathlib

from setuptools import setup
from setuptools.dist import Distribution

HERE = pathlib.Path(__file__).resolve().parent
DOCS_URL = "https://opensees.grit.hr"
BUILD_DATE = (os.environ.get("OPENSEESPY_BUILD_DATE")
              or datetime.datetime.now(datetime.timezone.utc).date().isoformat())


class BinaryDistribution(Distribution):
    def has_ext_modules(self):
        return True


(HERE / "openseespy" / "_build_info.py").write_text(
    f'BUILD_DATE = "{BUILD_DATE}"\nDOCS_URL = "{DOCS_URL}"\n', encoding="utf-8")

readme = (HERE / "README.md").read_text(encoding="utf-8").replace("@BUILD_DATE@", BUILD_DATE)

setup(
    distclass=BinaryDistribution,
    description=f"OpenSeesPy (OPS_VERSION 3.8.5-grit), build {BUILD_DATE}. Dokumentacija: {DOCS_URL}",
    long_description=readme,
    long_description_content_type="text/markdown",
)
