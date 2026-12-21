"""Tests for the ``openseespy.units`` dimensional unit system package.

Covers:
- Exact algebraic dimensional consistency across all 16 built-in systems
  (European/Eurocode SI bases: ``kN_m``, ``eurocode``, ``N_mm``, ``kN_mm``,
  ``kN_cm``, ``MN_m``, ``si``, ``mks``, ``cgs``; US/Imperial Xara systems:
  ``fps``, ``english``, ``ips``, ``fks``, ``iks``, ``fas``, ``ias``).
- ``Dimension`` scalar/list/tuple/nested-sequence scaling and interoperability
  with plain Python floats.
- ``spacing(...)``, ``dim(...)``, ``convert(...)``, ``get_system(...)``,
  ``list_systems()``, and CLI ``python -m openseespy.units``.
- End-to-end OpenSeesPy physical invariance test: an identical Eurocode RC
  cantilever column (static tip deflection, base moment, and fundamental
  eigenperiod) solved in ``si``, ``kN_m``, ``N_mm``, ``kN_cm``, ``MN_m``,
  and ``iks`` must agree to machine precision (``rel=1e-10``).
"""
from __future__ import annotations

import importlib
import math
import os
import subprocess
import sys
from pathlib import Path

import pytest

# Ensure the in-repo ``pkg/`` directory is importable during CMake/pytest runs
# where ``openseespy-grit`` has not yet been pip-installed into site-packages.
_PKG_DIR = str(Path(__file__).resolve().parent.parent / "pkg")
if _PKG_DIR not in sys.path:
    sys.path.insert(0, _PKG_DIR)

import openseespy.units as units
from openseespy.units import (
    STANDARD_GRAVITY_SI,
    Dimension,
    UnitSystem,
    convert,
    get_system,
    list_systems,
    spacing,
)

ALL_SUBMODULES = (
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
)


def _import_ops():
    try:
        import opensees as ops  # raw CMake build (opensees.pyd / opensees.so)
        return ops
    except ImportError:
        import openseespy.opensees as ops  # installed wheel
        return ops


@pytest.mark.parametrize("name", ALL_SUBMODULES)
def test_dimensional_consistency_all_systems(name: str):
    """Verify F=m*a, sigma=F/A, E=F*L, W=rho*V*g, and exact area/volume/inertia powers."""
    mod = importlib.import_module(f"openseespy.units.{name}")
    u = get_system(name)

    # Module attribute matches get_system()
    assert getattr(units, name) is mod
    assert mod.SYSTEM is u

    # Exact geometric powers (catching Xara's historical m2/cm2 swap bug)
    assert mod.mm2 == pytest.approx(mod.mm ** 2, rel=1e-14)
    assert mod.cm2 == pytest.approx(mod.cm ** 2, rel=1e-14)
    assert mod.m2 == pytest.approx(mod.m ** 2, rel=1e-14)
    assert mod.in2 == pytest.approx(mod.inch ** 2, rel=1e-14)
    assert mod.ft2 == pytest.approx(mod.ft ** 2, rel=1e-14)

    assert mod.mm3 == pytest.approx(mod.mm ** 3, rel=1e-14)
    assert mod.cm3 == pytest.approx(mod.cm ** 3, rel=1e-14)
    assert mod.m3 == pytest.approx(mod.m ** 3, rel=1e-14)
    assert mod.in3 == pytest.approx(mod.inch ** 3, rel=1e-14)
    assert mod.ft3 == pytest.approx(mod.ft ** 3, rel=1e-14)

    assert mod.mm4 == pytest.approx(mod.mm ** 4, rel=1e-14)
    assert mod.cm4 == pytest.approx(mod.cm ** 4, rel=1e-14)
    assert mod.m4 == pytest.approx(mod.m ** 4, rel=1e-14)
    assert mod.in4 == pytest.approx(mod.inch ** 4, rel=1e-14)
    assert mod.ft4 == pytest.approx(mod.ft ** 4, rel=1e-14)

    # Length ratios
    assert mod.m / mod.mm == pytest.approx(1000.0, rel=1e-14)
    assert mod.m / mod.cm == pytest.approx(100.0, rel=1e-14)
    assert mod.ft / mod.inch == pytest.approx(12.0, rel=1e-14)
    assert mod.inch / mod.mm == pytest.approx(25.4, rel=1e-14)

    # Newton's second law: 1 N = 1 kg * 1 m/s^2
    assert mod.N == pytest.approx(mod.kg * mod.mps2, rel=1e-14)
    assert mod.kN == pytest.approx(mod.t * mod.mps2, rel=1e-14)
    assert mod.lbf == pytest.approx(mod.slug * mod.fps2, rel=1e-14)
    assert mod.lbf == pytest.approx(mod.lbm * mod.g, rel=1e-14)
    assert mod.kgf == pytest.approx(mod.kg * mod.g, rel=1e-14)
    assert mod.dyn == pytest.approx(mod.gm * mod.cmps2, rel=1e-14)

    # Stress = Force / Area
    assert mod.Pa == pytest.approx(mod.N / mod.m2, rel=1e-14)
    assert mod.kPa == pytest.approx(mod.kN / mod.m2, rel=1e-14)
    assert mod.MPa == pytest.approx(mod.N / mod.mm2, rel=1e-14)
    assert mod.MPa == pytest.approx(mod.N_mm2, rel=1e-14)
    assert mod.GPa == pytest.approx(1000.0 * mod.MPa, rel=1e-14)
    assert mod.kN_cm2 == pytest.approx(10.0 * mod.MPa, rel=1e-14)
    assert mod.psi == pytest.approx(mod.lbf / mod.in2, rel=1e-14)
    assert mod.ksi == pytest.approx(mod.kip / mod.in2, rel=1e-14)
    assert mod.psf == pytest.approx(mod.lbf / mod.ft2, rel=1e-14)
    assert mod.ksf == pytest.approx(mod.kip / mod.ft2, rel=1e-14)

    # Moment / Energy = Force * Length
    assert mod.Nm == pytest.approx(mod.N * mod.m, rel=1e-14)
    assert mod.kNm == pytest.approx(mod.kN * mod.m, rel=1e-14)
    assert mod.MNm == pytest.approx(mod.MN * mod.m, rel=1e-14)
    assert mod.Nmm == pytest.approx(mod.N * mod.mm, rel=1e-14)
    assert mod.kNmm == pytest.approx(mod.kN * mod.mm, rel=1e-14)
    assert mod.kipft == pytest.approx(mod.kip * mod.ft, rel=1e-14)
    assert mod.kipin == pytest.approx(mod.kip * mod.inch, rel=1e-14)

    # Line loads & stiffnesses = Force / Length
    assert mod.kN_m == pytest.approx(mod.kN / mod.m, rel=1e-14)
    assert mod.N_mm == pytest.approx(mod.N / mod.mm, rel=1e-14)
    assert mod.kN_mm == pytest.approx(mod.kN / mod.mm, rel=1e-14)
    assert mod.kN_cm == pytest.approx(mod.kN / mod.cm, rel=1e-14)

    # Mass density and unit weight: W = rho * g
    assert mod.kg_m3 == pytest.approx(mod.kg / mod.m3, rel=1e-14)
    assert mod.t_m3 == pytest.approx(mod.t / mod.m3, rel=1e-14)
    assert mod.t_mm3 == pytest.approx(mod.t / mod.mm3, rel=1e-14)
    assert mod.g_cm3 == pytest.approx(mod.gm / mod.cm3, rel=1e-14)
    assert mod.kN_m3 == pytest.approx(mod.kN / mod.m3, rel=1e-14)
    assert 1000.0 * mod.kg_m3 * mod.g == pytest.approx(STANDARD_GRAVITY_SI * mod.kN_m3, rel=1e-14)

    # Angular velocity: 60 rpm = 1 rev/s = 2*pi rad/s (catching Xara's 2*pi bug)
    assert 60.0 * mod.rpm == pytest.approx(2.0 * math.pi * mod.radps, rel=1e-14)
    assert mod.g / mod.mps2 == pytest.approx(STANDARD_GRAVITY_SI, rel=1e-14)


def test_eurocode_base_values():
    """Verify exact numerical base values expected by Croatian & European engineers."""
    # kN_m (Eurocode frames & bridges): base = kN, m, s -> mass = t, stress = kPa
    from openseespy.units import kN_m, eurocode, N_mm, kN_mm, kN_cm, MN_m, si

    assert kN_m.m == pytest.approx(1.0)
    assert kN_m.kN == pytest.approx(1.0)
    assert kN_m.s == pytest.approx(1.0)
    assert kN_m.t == pytest.approx(1.0)
    assert kN_m.kg == pytest.approx(1e-3)
    assert kN_m.kPa == pytest.approx(1.0)
    assert kN_m.MPa == pytest.approx(1e3)
    assert kN_m.GPa == pytest.approx(1e6)
    assert kN_m.kNm == pytest.approx(1.0)
    assert kN_m.kN_m == pytest.approx(1.0)
    assert kN_m.kN_m3 == pytest.approx(1.0)
    assert 2500.0 * kN_m.kg_m3 == pytest.approx(2.5)
    assert kN_m.g == pytest.approx(9.80665)

    # eurocode is an exact alias of kN_m
    assert eurocode.MPa == pytest.approx(kN_m.MPa)
    assert eurocode.t == pytest.approx(kN_m.t)

    # N_mm (Eurocode continuum / STKO / Abaqus): base = N, mm, s -> mass = t, stress = MPa
    assert N_mm.mm == pytest.approx(1.0)
    assert N_mm.m == pytest.approx(1000.0)
    assert N_mm.N == pytest.approx(1.0)
    assert N_mm.kN == pytest.approx(1000.0)
    assert N_mm.MPa == pytest.approx(1.0)
    assert N_mm.GPa == pytest.approx(1000.0)
    assert N_mm.t == pytest.approx(1.0)
    assert N_mm.kg == pytest.approx(1e-3)
    assert 2500.0 * N_mm.kg_m3 == pytest.approx(2.5e-9)
    assert 7850.0 * N_mm.kg_m3 == pytest.approx(7.85e-9)
    assert N_mm.g == pytest.approx(9806.65)

    # kN_mm: base = kN, mm, s -> stress = GPa, mass = 1000 t
    assert kN_mm.kN == pytest.approx(1.0)
    assert kN_mm.mm == pytest.approx(1.0)
    assert kN_mm.GPa == pytest.approx(1.0)
    assert kN_mm.MPa == pytest.approx(1e-3)

    # kN_cm: base = kN, cm, s -> stress = kN/cm^2 = 10 MPa
    assert kN_cm.kN == pytest.approx(1.0)
    assert kN_cm.cm == pytest.approx(1.0)
    assert kN_cm.kN_cm2 == pytest.approx(1.0)
    assert kN_cm.MPa == pytest.approx(0.1)

    # MN_m: base = MN, m, s -> stress = MPa, mass = 1000 t
    assert MN_m.MN == pytest.approx(1.0)
    assert MN_m.m == pytest.approx(1.0)
    assert MN_m.MPa == pytest.approx(1.0)
    assert MN_m.GPa == pytest.approx(1000.0)

    # si: base = N, m, s -> mass = kg, stress = Pa
    assert si.N == pytest.approx(1.0)
    assert si.m == pytest.approx(1.0)
    assert si.kg == pytest.approx(1.0)
    assert si.Pa == pytest.approx(1.0)
    assert si.MPa == pytest.approx(1e6)


def test_dimension_scaling_spacing_convert_and_cli():
    """Verify Dimension sequence scaling, spacing(), dim(), convert(), and CLI."""
    from openseespy.units.N_mm import m, mm, cm, kN, MPa, N
    from openseespy.units.fps import ft, inch, dim

    # Scalar and sequence scaling
    assert isinstance(m, Dimension)
    assert isinstance(m, float)
    assert [0, 3, 6] * m == pytest.approx([0.0, 3000.0, 6000.0])
    assert m * (1, 2, 3) == (1000.0, 2000.0, 3000.0)
    nested = [[0, 4], [4, 8]] * m
    assert nested == [[0.0, 4000.0], [4000.0, 8000.0]]

    # Grid spacing helper (Xara-compatible matmul syntax)
    assert (4 @ spacing(6 * m, "l")) == pytest.approx([0.0, 6000.0, 12000.0, 18000.0, 24000.0])
    assert (4 @ spacing(6 * m, "c")) == pytest.approx([-12000.0, -6000.0, 0.0, 6000.0, 12000.0])
    assert (2 @ spacing(5 * m, "r")) == pytest.approx([-10000.0, -5000.0, 0.0])
    assert (spacing(100 * cm, "l") @ 3) == pytest.approx([0.0, 1000.0, 2000.0, 3000.0])

    # Architectural feet-inches helper
    assert dim("12-6") == pytest.approx(12.0 * ft + 6.0 * inch, rel=1e-14)

    # Explicit unit conversion helper
    assert convert(30.0, MPa, N / mm ** 2) == pytest.approx(30.0, rel=1e-14)
    assert convert(50.0, kN, N) == pytest.approx(50000.0, rel=1e-14)

    # Registry inspection & error handling
    systems = list_systems()
    for required in ("kN_m", "eurocode", "N_mm", "kN_mm", "kN_cm", "MN_m", "si", "iks", "fps"):
        assert required in systems
    with pytest.raises(ValueError):
        get_system("nonexistent_system")

    # CLI module execution
    env = dict(os.environ)
    env["PYTHONPATH"] = _PKG_DIR + (os.pathsep + env["PYTHONPATH"] if env.get("PYTHONPATH") else "")
    proc = subprocess.run(
        [sys.executable, "-m", "openseespy.units", "kN_m"],
        capture_output=True,
        text=True,
        check=True,
        env=env,
    )
    assert "System 'kN_m'" in proc.stdout
    assert "MPa" in proc.stdout


@pytest.mark.parametrize("sys_name", ["si", "kN_m", "N_mm", "kN_cm", "MN_m", "iks"])
def test_opensees_cantilever_physical_invariance(sys_name: str):
    """Same Eurocode RC cantilever solved in 6 unit systems must give identical physical results.

    Physical problem (Eurocode 2 C30/37 column):
    - Length:       L = 4.0 m
    - Cross-section: b = 30 cm, h = 50 cm  -> A = 0.15 m^2, I = b*h^3/12 = 0.003125 m^4
    - Elasticity:   E = 33.0 GPa
    - Tip mass:     M = 12.0 t (12,000 kg)
    - Tip load:     P = 50.0 kN
    Analytical solutions:
    - Static tip deflection: delta = P * L^3 / (3 * E * I) = 10.341880341880342 mm
    - Base bending moment:   M_base = P * L                = 200.0 kNm
    - Fundamental period:    T_1 = 2*pi * sqrt(M * L^3 / (3 * E * I)) = 0.31331467225... s
    """
    ops = _import_ops()
    u: UnitSystem = get_system(sys_name)

    L = 4.0 * u.m
    b = 30.0 * u.cm
    h = 50.0 * u.cm
    A = b * h
    Iz = b * (h ** 3) / 12.0
    E = 33.0 * u.GPa
    M_tip = 12.0 * u.t
    P_tip = 50.0 * u.kN

    ops.wipe()
    ops.model("basic", "-ndm", 2, "-ndf", 3)
    ops.node(1, 0.0, 0.0)
    ops.node(2, 0.0, L)
    ops.fix(1, 1, 1, 1)
    ops.mass(2, M_tip, 0.0, 0.0)

    ops.geomTransf("Linear", 1)
    ops.element("elasticBeamColumn", 1, 1, 2, A, E, Iz, 1)

    # 1. Modal analysis -> fundamental period T1 [s]
    lam = ops.eigen("-fullGenLapack", 1)[0]
    omega = math.sqrt(lam)  # rad / (base time)
    T1_s = (2.0 * math.pi / omega) / u.s

    # 2. Static pushover -> tip deflection [mm] and base moment [kNm]
    ops.timeSeries("Linear", 1)
    ops.pattern("Plain", 1, 1)
    ops.load(2, P_tip, 0.0, 0.0)

    ops.system("BandGeneral")
    ops.numberer("Plain")
    ops.constraints("Plain")
    ops.integrator("LoadControl", 1.0)
    ops.algorithm("Linear")
    ops.analysis("Static")
    assert ops.analyze(1) == 0

    ops.reactions()
    disp_mm = ops.nodeDisp(2, 1) / u.mm
    moment_kNm = abs(ops.nodeReaction(1, 3)) / u.kNm
    ops.wipe()

    # Exact closed-form analytical targets in SI / Eurocode output units
    L_si = 4.0
    E_si = 33.0e9
    I_si = 0.30 * (0.50 ** 3) / 12.0
    P_si = 50.0e3
    M_si = 12000.0
    expected_disp_mm = (P_si * (L_si ** 3) / (3.0 * E_si * I_si)) * 1000.0
    expected_moment_kNm = (P_si * L_si) / 1000.0
    expected_T1_s = 2.0 * math.pi * math.sqrt(M_si * (L_si ** 3) / (3.0 * E_si * I_si))

    assert disp_mm == pytest.approx(expected_disp_mm, rel=1e-10)
    assert moment_kNm == pytest.approx(expected_moment_kNm, rel=1e-10)
    assert T1_s == pytest.approx(expected_T1_s, rel=1e-10)
