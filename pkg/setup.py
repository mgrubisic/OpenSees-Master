"""Wheel s oznakom platforme (cp3XX-cp3XX-<plat>), a ne py3-none-any.

Paket sadrži unaprijed kompilirani modul opensees.pyd / opensees.so, pa
setuptools mora znati da distribucija nije čisti Python.
"""
from setuptools import setup
from setuptools.dist import Distribution


class BinaryDistribution(Distribution):
    def has_ext_modules(self):
        return True


setup(distclass=BinaryDistribution)
