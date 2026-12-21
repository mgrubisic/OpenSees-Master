"""Dimensional unit systems for OpenSeesPy (inspired by Xara, with Eurocode bases).

Every unit system is derived algebraically from three fundamental SI scales
``(L0, F0, T0)`` (base length in m, base force in N, base time in s) so that
Newton's second law (``F = m * a``), stress (``sigma = F / A``), energy
(``E = F * L``), and mass density (``rho = m / L**3``) are guaranteed to be
dimensionally consistent to IEEE-754 double precision.

Quick start (Eurocode / Croatia & EU standard systems)::

    from openseespy.units.kN_m import m, cm, mm, kN, MPa, GPa, kNm, kg, t, s, g
    from openseespy.units.N_mm import m, mm, N, kN, MPa, GPa, t, kg_m3, s, g
    from openseespy.units.si   import m, mm, N, kN, Pa, MPa, GPa, kg, s, g
"""
from __future__ import annotations

import math
from typing import Any, Dict, Iterable, List, Tuple

__all__ = [
    "Dimension",
    "SpacedDimensions",
    "UnitSystem",
    "spacing",
    "get_system",
    "list_systems",
    "convert",
    "STANDARD_GRAVITY_SI",
]

# Exact CODATA / ISO 80000-3 standard constants in SI (m, N, s, kg)
STANDARD_GRAVITY_SI: float = 9.80665        # m/s^2 (exact)
INCH_IN_M: float = 0.0254                   # m (exact)
FOOT_IN_M: float = 0.3048                   # m (exact)
YARD_IN_M: float = 0.9144                   # m (exact)
MILE_IN_M: float = 1609.344                 # m (exact)
LBM_IN_KG: float = 0.45359237               # kg (exact)
LBF_IN_N: float = LBM_IN_KG * STANDARD_GRAVITY_SI  # 4.4482216152605 N (exact)
KIP_IN_N: float = 1000.0 * LBF_IN_N         # 4448.2216152605 N
SLUG_IN_KG: float = LBF_IN_N / FOOT_IN_M    # 14.593902937206364 kg


class SpacedDimensions:
    """Grid coordinate generator compatible with Xara's ``n @ spacing(step, just)``."""

    def __init__(self, step: float, justification: str = "l"):
        if justification not in ("c", "centered", "l", "left", "r", "right"):
            raise ValueError(
                f"Unknown justification '{justification}'. Use 'l'/'left', 'c'/'centered', or 'r'/'right'."
            )
        self.step = float(step)
        self.justification = justification

    def __matmul__(self, num: int) -> List[float]:
        if not isinstance(num, int) or num < 0:
            raise ValueError("Grid count must be a non-negative integer.")
        total = self.step * num
        if self.justification in ("c", "centered"):
            begin = -0.5 * total
        elif self.justification in ("r", "right"):
            begin = -total
        else:
            begin = 0.0
        return [begin + self.step * i for i in range(num + 1)]

    def __rmatmul__(self, num: int) -> List[float]:
        return self.__matmul__(num)


def spacing(step: float, justification: str = "l") -> SpacedDimensions:
    """Create a grid spacing helper usable as ``4 @ spacing(6*m, 'c')``."""
    return SpacedDimensions(step, justification)


class Dimension(float):
    """Float subclass supporting scalar, sequence, and nested-sequence scaling.

    Instances behave as standard Python ``float`` values when passed to any
    OpenSeesPy C++ API function (``ops.node``, ``ops.uniaxialMaterial``, etc.),
    and additionally allow scaling lists/tuples such as ``[0, 3, 6] * m``.
    """

    def __mul__(self, other: Any) -> Any:
        if isinstance(other, (int, float)):
            return float.__mul__(self, float(other))
        if isinstance(other, (list, tuple)):
            return type(other)(self * item for item in other)
        # Delegate to NumPy arrays or custom types via NotImplemented
        return NotImplemented

    def __rmul__(self, other: Any) -> Any:
        if isinstance(other, (int, float)):
            return float.__mul__(self, float(other))
        if isinstance(other, (list, tuple)):
            return type(other)(self * item for item in other)
        return NotImplemented


def _make_unit_table(
    length_m: float,
    force_N: float,
    time_s: float = 1.0,
) -> Dict[str, Dimension]:
    """Derive a complete, dimensionally exact unit table from (L0, F0, T0)."""
    L0 = float(length_m)
    F0 = float(force_N)
    T0 = float(time_s)

    M0 = F0 * (T0 ** 2) / L0       # base mass in kg
    P0 = F0 / (L0 ** 2)            # base stress/pressure in Pa (N/m^2)
    E0 = F0 * L0                   # base moment/energy in N*m (J)
    V0 = L0 / T0                   # base velocity in m/s
    A0 = L0 / (T0 ** 2)            # base acceleration in m/s^2
    R0 = M0 / (L0 ** 3)            # base mass density in kg/m^3
    W0 = F0 / (L0 ** 3)            # base unit weight in N/m^3
    Q0 = F0 / L0                   # base line load / stiffness in N/m

    D = Dimension

    # Length
    mm = D(1e-3 / L0)
    cm = D(1e-2 / L0)
    dm = D(1e-1 / L0)
    m  = D(1.0 / L0)
    km = D(1e3 / L0)
    inch = D(INCH_IN_M / L0)
    ft = D(FOOT_IN_M / L0)
    yd = D(YARD_IN_M / L0)
    mi = D(MILE_IN_M / L0)

    # Area (exact L^2)
    mm2 = D((1e-3 / L0) ** 2)
    cm2 = D((1e-2 / L0) ** 2)
    dm2 = D((1e-1 / L0) ** 2)
    m2  = D((1.0 / L0) ** 2)
    km2 = D((1e3 / L0) ** 2)
    in2 = D((INCH_IN_M / L0) ** 2)
    ft2 = D((FOOT_IN_M / L0) ** 2)
    yd2 = D((YARD_IN_M / L0) ** 2)
    mi2 = D((MILE_IN_M / L0) ** 2)

    # Volume (exact L^3)
    mm3 = D((1e-3 / L0) ** 3)
    cm3 = D((1e-2 / L0) ** 3)
    dm3 = D((1e-1 / L0) ** 3)
    m3  = D((1.0 / L0) ** 3)
    km3 = D((1e3 / L0) ** 3)
    in3 = D((INCH_IN_M / L0) ** 3)
    ft3 = D((FOOT_IN_M / L0) ** 3)
    yd3 = D((YARD_IN_M / L0) ** 3)
    mi3 = D((MILE_IN_M / L0) ** 3)

    # Second moment of area / moment of inertia (exact L^4)
    mm4 = D((1e-3 / L0) ** 4)
    cm4 = D((1e-2 / L0) ** 4)
    m4  = D((1.0 / L0) ** 4)
    in4 = D((INCH_IN_M / L0) ** 4)
    ft4 = D((FOOT_IN_M / L0) ** 4)

    # Angle & constants
    pi = D(math.pi)
    rad = D(1.0)
    deg = D(math.pi / 180.0)
    arcmin = D(math.pi / (180.0 * 60.0))
    arcsec = D(math.pi / (180.0 * 3600.0))

    # Time
    ms = D(1e-3 / T0)
    s  = D(1.0 / T0)
    minute = D(60.0 / T0)
    hr = D(3600.0 / T0)
    day = D(86400.0 / T0)
    wk = D(604800.0 / T0)
    yr = D(31536000.0 / T0)

    # Frequency & angular velocity
    Hz = D(T0)
    kHz = D(1e3 * T0)
    radps = D(T0)
    rpm = D((2.0 * math.pi / 60.0) * T0)

    # Force
    N   = D(1.0 / F0)
    kN  = D(1e3 / F0)
    MN  = D(1e6 / F0)
    GN  = D(1e9 / F0)
    dyn = D(1e-5 / F0)
    pdl = D((LBM_IN_KG * FOOT_IN_M) / F0)
    lbf = D(LBF_IN_N / F0)
    kip = D(KIP_IN_N / F0)
    kgf = D(STANDARD_GRAVITY_SI / F0)
    tf  = D(1000.0 * STANDARD_GRAVITY_SI / F0)

    # Moment / torque / energy
    Nm    = D(1.0 / E0)
    kNm   = D(1e3 / E0)
    MNm   = D(1e6 / E0)
    Nmm   = D(1e-3 / E0)
    kNmm  = D(1.0 / E0)
    J     = D(1.0 / E0)
    kJ    = D(1e3 / E0)
    MJ    = D(1e6 / E0)
    lbfft = D((LBF_IN_N * FOOT_IN_M) / E0)
    lbfin = D((LBF_IN_N * INCH_IN_M) / E0)
    kipft = D((KIP_IN_N * FOOT_IN_M) / E0)
    kipin = D((KIP_IN_N * INCH_IN_M) / E0)

    # Mass (exact M0 = F0 * T0^2 / L0)
    mg    = D(1e-6 / M0)
    gm    = D(1e-3 / M0)
    kg    = D(1.0 / M0)
    tonne = D(1000.0 / M0)
    lbm   = D(LBM_IN_KG / M0)
    slug  = D(SLUG_IN_KG / M0)
    oz    = D((LBM_IN_KG / 16.0) / M0)

    # Mass density
    kg_m3 = D(1.0 / R0)
    t_m3  = D(1000.0 / R0)
    t_mm3 = D(1e12 / R0)
    g_cm3 = D(1000.0 / R0)

    # Stress / Pressure / Elastic modulus
    Pa   = D(1.0 / P0)
    kPa  = D(1e3 / P0)
    MPa  = D(1e6 / P0)
    GPa  = D(1e9 / P0)
    bar  = D(1e5 / P0)
    atm  = D(101325.0 / P0)
    torr = D((101325.0 / 760.0) / P0)
    psi  = D((LBF_IN_N / (INCH_IN_M ** 2)) / P0)
    ksi  = D((KIP_IN_N / (INCH_IN_M ** 2)) / P0)
    psf  = D((LBF_IN_N / (FOOT_IN_M ** 2)) / P0)
    ksf  = D((KIP_IN_N / (FOOT_IN_M ** 2)) / P0)
    N_mm2  = MPa
    kN_cm2 = D(1e7 / P0)
    kN_m2  = kPa
    N_m2   = Pa

    # Line loads & stiffnesses (F / L)
    N_m  = D(1.0 / Q0)
    kN_m = D(1e3 / Q0)
    MN_m = D(1e6 / Q0)
    N_mm = D(1e3 / Q0)
    kN_mm = D(1e6 / Q0)
    kN_cm = D(1e5 / Q0)
    lbf_ft = D((LBF_IN_N / FOOT_IN_M) / Q0)
    kip_ft = D((KIP_IN_N / FOOT_IN_M) / Q0)
    lbf_in = D((LBF_IN_N / INCH_IN_M) / Q0)
    kip_in = D((KIP_IN_N / INCH_IN_M) / Q0)

    # Unit weights (F / L^3)
    N_m3  = D(1.0 / W0)
    kN_m3 = D(1e3 / W0)
    N_mm3 = D(1e9 / W0)
    pcf   = D((LBF_IN_N / (FOOT_IN_M ** 3)) / W0)
    pci   = D((LBF_IN_N / (INCH_IN_M ** 3)) / W0)
    kcf   = D((KIP_IN_N / (FOOT_IN_M ** 3)) / W0)

    # Velocity
    mmps = D(1e-3 / V0)
    cmps = D(1e-2 / V0)
    mps  = D(1.0 / V0)
    kps  = D(1e3 / V0)
    ips  = D(INCH_IN_M / V0)
    fps  = D(FOOT_IN_M / V0)
    yps  = D(YARD_IN_M / V0)
    mph  = D((MILE_IN_M / 3600.0) / V0)
    kmh  = D((1000.0 / 3600.0) / V0)

    # Acceleration (seismic engineering: g, gal, mgal)
    mmps2 = D(1e-3 / A0)
    cmps2 = D(1e-2 / A0)
    mps2  = D(1.0 / A0)
    kps2  = D(1e3 / A0)
    ips2  = D(INCH_IN_M / A0)
    fps2  = D(FOOT_IN_M / A0)
    yps2  = D(YARD_IN_M / A0)
    g       = D(STANDARD_GRAVITY_SI / A0)
    gravity = g
    gal     = cmps2
    mgal    = D(1e-5 / A0)
    mg_acc  = D((1e-3 * STANDARD_GRAVITY_SI) / A0)

    # Amount
    mol = D(1.0)

    return {
        # Base scales (metadata)
        "BASE_LENGTH_M": D(L0),
        "BASE_FORCE_N": D(F0),
        "BASE_TIME_S": D(T0),
        "BASE_MASS_KG": D(M0),
        "BASE_STRESS_PA": D(P0),
        # Length
        "mm": mm, "millimeter": mm, "millimetre": mm,
        "cm": cm, "centimeter": cm, "centimetre": cm,
        "dm": dm, "decimeter": dm, "decimetre": dm,
        "m": m, "meter": m, "metre": m,
        "km": km, "kilometer": km, "kilometre": km,
        "inch": inch, "in_": inch,
        "ft": ft, "foot": ft,
        "yd": yd, "yard": yd,
        "mi": mi, "mile": mi,
        # Area
        "mm2": mm2, "cm2": cm2, "dm2": dm2, "m2": m2, "km2": km2,
        "in2": in2, "inch2": in2, "ft2": ft2, "feet2": ft2,
        "yd2": yd2, "yard2": yd2, "mi2": mi2, "mile2": mi2,
        # Volume
        "mm3": mm3, "cm3": cm3, "dm3": dm3, "m3": m3, "km3": km3,
        "in3": in3, "inch3": in3, "ft3": ft3, "foot3": ft3,
        "yd3": yd3, "cyd": yd3, "yard3": yd3, "mi3": mi3, "mile3": mi3,
        # Second moment of area
        "mm4": mm4, "cm4": cm4, "m4": m4, "in4": in4, "ft4": ft4,
        # Angle & constants
        "pi": pi,
        "rad": rad, "radian": rad,
        "deg": deg, "degree": deg,
        "arcmin": arcmin, "arcsec": arcsec,
        # Time
        "ms": ms, "millisecond": ms,
        "s": s, "sec": s, "second": s,
        "min": minute, "minute": minute,
        "hr": hr, "hour": hr,
        "day": day, "wk": wk, "week": wk, "yr": yr, "year": yr,
        # Frequency & angular velocity
        "Hz": Hz, "hertz": Hz, "kHz": kHz,
        "radps": radps, "rpm": rpm, "revpm": rpm,
        # Force
        "N": N, "newton": N,
        "kN": kN, "kilonewton": kN,
        "MN": MN, "meganewton": MN,
        "GN": GN, "giganewton": GN,
        "dyn": dyn, "dyne": dyn,
        "pdl": pdl, "poundal": pdl,
        "lbf": lbf, "poundf": lbf,
        "kip": kip, "klbf": kip,
        "kgf": kgf, "tf": tf,
        # Moment / energy
        "Nm": Nm, "kNm": kNm, "MNm": MNm, "Nmm": Nmm, "kNmm": kNmm,
        "J": J, "joule": J, "kJ": kJ, "MJ": MJ,
        "lbfft": lbfft, "lbfin": lbfin, "kipft": kipft, "kipin": kipin,
        # Mass
        "mg": mg,
        "gm": gm, "gram": gm,
        "kg": kg, "kilogram": kg,
        "t": tonne, "tonne": tonne, "Mg": tonne, "ton_metric": tonne,
        "lbm": lbm, "slug": slug, "oz": oz, "ounce": oz,
        # Mass density
        "kg_m3": kg_m3, "t_m3": t_m3, "t_mm3": t_mm3, "g_cm3": g_cm3,
        # Stress / pressure
        "Pa": Pa, "pascal": Pa,
        "kPa": kPa, "kilopascal": kPa,
        "MPa": MPa, "megapascal": MPa,
        "GPa": GPa, "gigapascal": GPa,
        "bar": bar, "atm": atm, "atmosphere": atm, "torr": torr,
        "psi": psi, "ksi": ksi, "psf": psf, "ksf": ksf,
        "N_mm2": N_mm2, "kN_cm2": kN_cm2, "kN_m2": kN_m2, "N_m2": N_m2,
        # Line loads & stiffnesses
        "N_m": N_m, "kN_m": kN_m, "MN_m": MN_m,
        "N_mm": N_mm, "kN_mm": kN_mm, "kN_cm": kN_cm,
        "lbf_ft": lbf_ft, "kip_ft": kip_ft, "lbf_in": lbf_in, "kip_in": kip_in,
        # Unit weight
        "N_m3": N_m3, "kN_m3": kN_m3, "N_mm3": N_mm3,
        "pcf": pcf, "pci": pci, "kcf": kcf,
        # Velocity
        "mmps": mmps, "cmps": cmps, "cps": cmps,
        "mps": mps, "kps": kps,
        "ips": ips, "inchps": ips, "fps": fps, "footps": fps,
        "yps": yps, "yardps": yps, "mph": mph, "kmh": kmh,
        # Acceleration
        "mmps2": mmps2, "cmps2": cmps2, "cps2": cmps2,
        "mps2": mps2, "kps2": kps2,
        "ips2": ips2, "inchps2": ips2, "fps2": fps2, "footps2": fps2,
        "yps2": yps2, "yardps2": yps2,
        "g": g, "gravity": gravity, "gal": gal, "mgal": mgal, "mg_acc": mg_acc,
        # Amount
        "mol": mol, "mole": mol,
    }


class UnitSystem:
    """Consistent system of physical units with attribute and dict access."""

    def __init__(
        self,
        name: str,
        length_m: float,
        force_N: float,
        time_s: float = 1.0,
        description: str = "",
    ):
        self.name = name
        self.description = description
        self.length_m = float(length_m)
        self.force_N = float(force_N)
        self.time_s = float(time_s)
        self._units: Dict[str, Dimension] = _make_unit_table(length_m, force_N, time_s)

    def __getattr__(self, name: str) -> Dimension:
        units = self.__dict__.get("_units")
        if units is not None and name in units:
            return units[name]
        raise AttributeError(f"UnitSystem '{self.name}' has no unit '{name}'")

    def __getitem__(self, name: str) -> Dimension:
        return self._units[name]

    def __contains__(self, name: str) -> bool:
        return name in self._units

    def keys(self) -> Iterable[str]:
        return self._units.keys()

    def as_dict(self) -> Dict[str, Dimension]:
        return dict(self._units)

    def dim(self, spec: str) -> float:
        """Parse architectural feet-inches string such as ``'12-6'`` -> ``12*ft + 6*inch``."""
        feet, inches = map(float, spec.split("-"))
        return feet * self.ft + inches * self.inch

    def spacing(self, step: Any, justification: str = "l") -> SpacedDimensions:
        if isinstance(step, str):
            step = self.dim(step)
        return SpacedDimensions(step, justification)

    def __repr__(self) -> str:
        return (
            f"UnitSystem({self.name!r}, L0={self.length_m} m, "
            f"F0={self.force_N} N, T0={self.time_s} s)"
        )


# Registry of built-in systems (Eurocode/SI + Xara/US systems)
_SYSTEM_SPECS: Dict[str, Tuple[float, float, float, str]] = {
    # European / Eurocode / SI bases
    "si":       (1.0,  1.0,       1.0, "SI / MKS base: N, m, s (mass: kg, stress: Pa)"),
    "mks":      (1.0,  1.0,       1.0, "SI / MKS base: N, m, s (mass: kg, stress: Pa)"),
    "kN_m":     (1.0,  1e3,       1.0, "Eurocode frame/bridge base: kN, m, s (mass: tonne, stress: kPa)"),
    "kN_m_s":   (1.0,  1e3,       1.0, "Alias of kN_m (Eurocode frame/bridge base: kN, m, s)"),
    "eurocode": (1.0,  1e3,       1.0, "Alias of kN_m (Eurocode structural base: kN, m, s)"),
    "ec":       (1.0,  1e3,       1.0, "Short alias of kN_m (Eurocode structural base: kN, m, s)"),
    "N_mm":     (1e-3, 1.0,       1.0, "Eurocode continuum/STKO base: N, mm, s (mass: tonne, stress: MPa)"),
    "N_mm_s":   (1e-3, 1.0,       1.0, "Alias of N_mm (Eurocode continuum/STKO base: N, mm, s)"),
    "kN_mm":    (1e-3, 1e3,       1.0, "Metric base: kN, mm, s (mass: 1000 t, stress: GPa)"),
    "kN_mm_s":  (1e-3, 1e3,       1.0, "Alias of kN_mm (kN, mm, s)"),
    "kN_cm":    (1e-2, 1e3,       1.0, "European RC/geotech base: kN, cm, s (mass: 100 t, stress: kN/cm^2 = 10 MPa)"),
    "kN_cm_s":  (1e-2, 1e3,       1.0, "Alias of kN_cm (kN, cm, s)"),
    "MN_m":     (1.0,  1e6,       1.0, "Large civil/dam base: MN, m, s (mass: 1000 t, stress: MPa)"),
    "MN_m_s":   (1.0,  1e6,       1.0, "Alias of MN_m (MN, m, s)"),
    "cgs":      (1e-2, 1e-5,      1.0, "CGS base: dyn, cm, s (mass: g, stress: Ba)"),
    # US / Imperial (Xara-compatible)
    "fps":      (FOOT_IN_M, LBF_IN_N, 1.0, "US foot-pound-second: lbf, ft, s (mass: slug, stress: psf)"),
    "english":  (FOOT_IN_M, LBF_IN_N, 1.0, "Alias of fps (US lbf, ft, s)"),
    "ips":      (INCH_IN_M, LBF_IN_N, 1.0, "US inch-pound-second: lbf, in, s (stress: psi)"),
    "fks":      (FOOT_IN_M, KIP_IN_N, 1.0, "US foot-kip-second: kip, ft, s (stress: ksf)"),
    "iks":      (INCH_IN_M, KIP_IN_N, 1.0, "US inch-kip-second: kip, in, s (stress: ksi)"),
    "fas":      (FOOT_IN_M, LBF_IN_N, 1.0, "US foot-pound-second (Xara fas alias)"),
    "ias":      (INCH_IN_M, LBF_IN_N, 1.0, "US inch-pound-second (Xara ias alias)"),
}

_CACHE: Dict[str, UnitSystem] = {}


def get_system(name: str) -> UnitSystem:
    """Return a built-in :class:`UnitSystem` by name (e.g. ``'kN_m'``, ``'N_mm'``, ``'si'``, ``'iks'``)."""
    if name not in _SYSTEM_SPECS:
        avail = ", ".join(sorted(_SYSTEM_SPECS))
        raise ValueError(f"Unknown unit system {name!r}. Available systems: {avail}")
    if name not in _CACHE:
        L0, F0, T0, desc = _SYSTEM_SPECS[name]
        _CACHE[name] = UnitSystem(name, L0, F0, T0, description=desc)
    return _CACHE[name]


def list_systems() -> Dict[str, str]:
    """Return a mapping of all built-in unit system names to their descriptions."""
    return {k: v[3] for k, v in _SYSTEM_SPECS.items()}


def convert(value: float, from_unit: float, to_unit: float) -> float:
    """Convert ``value`` expressed in ``from_unit`` into ``to_unit`` (both from the same system)."""
    return float(value) * float(from_unit) / float(to_unit)


def export_system_to_globals(name: str, module_globals: Dict[str, Any]) -> List[str]:
    """Populate a submodule's globals with all units of ``name`` and return ``__all__``."""
    sys_obj = get_system(name)
    table = sys_obj.as_dict()
    module_globals.update(table)
    module_globals["SYSTEM"] = sys_obj
    module_globals["spacing"] = spacing
    module_globals["convert"] = convert
    module_globals["dim"] = sys_obj.dim
    return sorted(table.keys()) + ["SYSTEM", "spacing", "convert", "dim"]
