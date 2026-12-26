"""Verification of nDMaterial MCFTBeamFiber2d (concrete with smeared, yielding stirrups, s22 = 0).

The reference solution below is written independently of the C++ kernel (spectral
decomposition of the strain tensor), and is valid for monotonic principal strains.
Units: kN, m.
"""
import json
import math
import random
import subprocess
import sys

import pytest

try:
    import opensees as ops
except ImportError:
    import openseespy.opensees as ops

FC, E0, EC, FT, ECU, RES, EF = 39.0e3, 0.0021, 31.0e6, 2.6e3, 0.006, 0.1, 0.0015
RY, EY, FYY, BY = 0.0025, 200.0e6, 550.0e3, 0.01


def _linspace(a, b, n):
    return [a + (b - a) * i / (n - 1) for i in range(n)]


def _walk(rng, sigma, n):
    x, out = 0.0, []
    for _ in range(n):
        x += rng.gauss(0.0, sigma)
        out.append(x)
    return out


def _model(exx, gxy, rhoy=RY, options=()):
    """One unit-area fiber with prescribed strains (e11, g12) at pseudo-times 1, 2, ..."""
    ops.wipe()
    ops.model("basic", "-ndm", 2, "-ndf", 3)
    ops.nDMaterial("MCFTBeamFiber2d", 1, -FC, -E0, EC, FT, rhoy, EY, FYY, BY,
                   "-epscu", ECU, "-fcres", RES, "-epsft", EF, *options)
    ops.section("NDFiber", 1)
    ops.fiber(0.0, 0.0, 1.0, 1)
    ops.node(1, 0.0, 0.0)
    ops.node(2, 0.0, 0.0)
    ops.fix(1, 1, 1, 1)
    ops.element("zeroLengthSection", 1, 1, 2, 1)
    ops.uniaxialMaterial("Elastic", 9, 1.0)
    ops.element("zeroLength", 2, 1, 2, "-mat", 9, "-dir", 6)  # keeps one free dof
    _load(exx, gxy)


def _load(exx, gxy):
    t = [float(i) for i in range(len(gxy) + 1)]
    for dof, h in ((1, exx), (2, gxy)):
        ops.timeSeries("Path", dof, "-time", *t, "-values", 0.0, *h)
        ops.pattern("Plain", dof, dof)
        ops.sp(2, dof, 1.0)


def _run(n):
    """n unit steps; rows of s11, s12 and the state response."""
    ops.wipeAnalysis()
    ops.constraints("Transformation")
    ops.numberer("Plain")
    ops.system("FullGeneral")
    ops.algorithm("Linear")
    ops.integrator("LoadControl", 1.0)
    ops.analysis("Static")
    out = []
    for _ in range(n):
        assert ops.analyze(1) == 0
        s = ops.eleResponse(1, "section", "force")
        out.append([s[0], s[2]] + list(ops.eleResponse(1, "section", "fiber", 0, "state")))
    return out


def _fiber(exx, gxy, rhoy=RY, options=()):
    _model(exx, gxy, rhoy, options)
    return _run(len(gxy))


def _reference(ex, ey, g, softening=1):
    """(s11, s22, s12) for monotonic principal strains, from the principal directions."""
    c, r = 0.5 * (ex + ey), math.hypot(0.5 * (ex - ey), 0.5 * g)
    th = 0.5 * math.atan2(g, ex - ey)
    e1, e2 = c + r, c - r
    s = []
    for e in (e1, e2):
        if e >= 0.0:
            s.append(EC * e if e <= FT / EC else FT * math.exp(-(e - FT / EC) / EF))
        else:
            n, k = -e / E0, EC * E0 / FC
            f = FC * (k * n - n * n) / (1 + (k - 2) * n) if n < 1 else \
                FC * max(RES, 1 - (1 - RES) * (-e - E0) / (ECU - E0))
            if softening == 1:
                f /= max(1.0, 0.8 + 0.34 * max(e1, 0.0) / E0)
            else:  # Vecchio and Collins (1993): strength and peak strain are both reduced
                cd = 0.35 * max(0.0, min(400.0, max(e1, 0.0) / -e) - 0.28) ** 0.8
                b = 1.0 / (1.0 + cd)
                m = min(n / b, 1.0)
                f = b * (FC * (k * m - m * m) / (1 + (k - 2) * m) if n < 1 else f)
            s.append(-f)
    cc, ss, cs = math.cos(th) ** 2, math.sin(th) ** 2, math.cos(th) * math.sin(th)
    ep = FYY / EY
    fs = EY * ey if abs(ey) <= ep else math.copysign(FYY + BY * EY * (abs(ey) - ep), ey)
    return s[0] * cc + s[1] * ss, s[0] * ss + s[1] * cc + RY * fs, (s[0] - s[1]) * cs


def test_monotonic_shear_against_independent_solution():
    g = _linspace(1e-5, 0.012, 1200)
    o = _fiber([2e-4 * min(1.0, x / 1e-4) for x in g], g)
    for i in range(20, len(g), 20):
        sx, sy, txy = _reference(o[i][2], o[i][3], g[i])
        assert abs(sy) < 0.1  # s22 = 0
        assert o[i][0] == pytest.approx(sx, abs=0.5)
        assert o[i][1] == pytest.approx(txy, abs=0.5)


def test_softening_1993_against_independent_solution():
    g = _linspace(1e-5, 0.012, 1200)
    o = _fiber([2e-4 * min(1.0, x / 1e-4) for x in g], g, options=("-softening", 2))
    for i in range(20, len(g), 20):
        sx, sy, txy = _reference(o[i][2], o[i][3], g[i], 2)
        assert abs(sy) < 0.1
        assert o[i][0] == pytest.approx(sx, abs=0.5)
        assert o[i][1] == pytest.approx(txy, abs=0.5)
    assert min(r[14] for r in o) < 0.7  # beta


def test_dowel_is_elastic_plastic_and_additive():
    gd, td = 5.0e5, 800.0
    g = _linspace(1e-5, 0.006, 300) + _linspace(0.006, -0.006, 600)[1:]
    ex = [2e-4] * len(g)
    a, b = _fiber(ex, g), _fiber(ex, g, options=("-dowel", gd, td))
    gp = 0.0
    for ra, rb, x in zip(a, b, g):
        t = max(-td, min(td, gd * (x - gp)))
        gp = x - t / gd
        assert rb[15] == pytest.approx(t, abs=1e-6)
        assert rb[1] - ra[1] == pytest.approx(t, abs=1e-3)
        assert rb[0] == pytest.approx(ra[0], abs=1e-3)


def test_dowel_softens_after_splitting():
    """Strength taud*(r + (1 - r)*exp(-k/ks)), k = accumulated plastic strain, solved here by bisection."""
    gd, td, ks, rd = 5.0e5, 800.0, 0.004, 0.2
    g = _linspace(1e-5, 0.01, 400) + _linspace(0.01, -0.01, 800)[1:]
    o = _fiber([2e-4] * len(g), g, options=("-dowel", gd, td, "-dowelSoft", ks, rd))
    gp = k = 0.0
    for r, x in zip(o, g):
        t = gd * (x - gp)

        def excess(q):
            return abs(t) - gd * q - td * (rd + (1.0 - rd) * math.exp(-(k + q) / ks))
        if excess(0.0) > 0.0:
            a, b = 0.0, abs(t) / gd
            for _ in range(100):
                m = 0.5 * (a + b)
                a, b = (m, b) if excess(m) > 0.0 else (a, m)
            gp += math.copysign(a, t)
            k += a
            t = gd * (x - gp)
        assert r[15] == pytest.approx(t, abs=1e-6)
        assert r[18] == pytest.approx(k, abs=1e-12)
    assert k > 4 * ks


def test_crack_slip_follows_the_rotation_lag():
    """Slip strains are subtracted from the total strains as in the DSFM; the stresses are coaxial with the rest."""
    lag, cs = 7.5, 0.55
    g = _linspace(1e-5, 0.012, 1200)
    o = _fiber([2e-4 * min(1.0, x / 1e-4) for x in g], g, options=("-softening", 2, "-crackSlip", lag, cs))
    assert max(math.degrees(abs(r[9] - r[16])) for r in o) == pytest.approx(lag, abs=1e-6)
    for i in range(100, len(g), 20):
        ex, ey, ts = o[i][2], o[i][3], o[i][16]
        gs = g[i] * math.cos(2 * ts) + (ey - ex) * math.sin(2 * ts)
        assert o[i][17] == pytest.approx(gs, abs=1e-12)
        nx = ex + 0.5 * gs * math.sin(2 * ts)
        ny = ey - 0.5 * gs * math.sin(2 * ts)
        ng = g[i] - gs * math.cos(2 * ts)
        c, r = 0.5 * (nx + ny), math.hypot(0.5 * (nx - ny), 0.5 * ng)
        assert math.sin(math.atan2(ng, nx - ny) - 2 * ts) == pytest.approx(0.0, abs=1e-9)
        assert (o[i][5], o[i][6]) == pytest.approx((c + r, c - r), abs=1e-12)
        beta = 1.0 / (1.0 + cs * 0.35 * max(0.0, min(400.0, (c + r) / (r - c)) - 0.28) ** 0.8)
        assert o[i][14] == pytest.approx(beta, rel=1e-9)
        fs = EY * ey if abs(ey) <= FYY / EY else FYY + BY * EY * (ey - FYY / EY)
        s1, s2 = o[i][7], o[i][8]
        assert abs(0.5 * (s1 + s2) - 0.5 * (s1 - s2) * math.cos(2 * ts) + RY * fs) < 0.1  # s22 = 0
        assert o[i][1] == pytest.approx(0.5 * (s1 - s2) * math.sin(2 * ts), abs=1e-6)


def test_dowel_vanishes_when_the_bar_yields():
    fyx = 500e3
    opt = ("-rhox", 0.02, 200e6, fyx, 0.0, "-dowel", 5.0e5, 800.0, "-dowelAxial")
    ex = _linspace(0.0, 1.2 * fyx / 200e6, 200)
    o = _fiber(ex, _linspace(1e-5, 0.02, 200), options=opt)
    for r, e in list(zip(o, ex))[50:]:
        w = min(1.0, 200e6 * e / fyx)
        assert r[15] == pytest.approx(800.0 * math.sqrt(max(0.0, 1.0 - w * w)), abs=1e-3)


def test_stirrups_yield():
    """After yielding, the stirrup stress follows the hardening branch, not Ey*eps."""
    g = _linspace(1e-5, 0.01, 1000)
    o = _fiber([2e-4 * min(1.0, x / 1e-4) for x in g], g)
    ey, fsy = o[-1][3], o[-1][11]
    assert ey > 3 * FYY / EY
    assert fsy == pytest.approx(FYY + BY * EY * (ey - FYY / EY), rel=1e-6)


@pytest.mark.parametrize("options", [(), ("-softening", 2, "-crackSlip", 7.5, 0.55)])
@pytest.mark.parametrize("rhoy", [0.0, 0.0005, 0.0025, 0.01])
def test_random_cyclic_paths_stay_bounded_and_in_equilibrium(rhoy, options):
    """Generic condensation wrappers can silently return huge stresses on such paths."""
    rng = random.Random(7)
    for amp in (1e-4, 1e-3, 1e-2):
        for r in _fiber(_walk(rng, amp / 5, 300), _walk(rng, amp / 5, 300), rhoy, options):
            assert all(math.isfinite(x) for x in r)
            assert max(abs(r[0]), abs(r[1])) <= 1.01 * FC
            # s22 from the principal stresses, the angle and the stirrup stress
            s22 = 0.5 * (r[7] + r[8]) - 0.5 * (r[7] - r[8]) * math.cos(2 * r[16]) + rhoy * r[11]
            assert abs(s22) < 1e-3


def test_section_newton_converges_beyond_stirrup_yielding():
    """Full Newton (consistent tangent) on a reinforced section under N, M and imposed shear strain."""
    ops.wipe()
    ops.model("basic", "-ndm", 2, "-ndf", 3)
    ops.nDMaterial("MCFTBeamFiber2d", 1, FC, E0, EC, FT, RY, EY, FYY, BY, "-epscu", 0.02, "-epsft", 0.0015)
    ops.nDMaterial("MCFTBeamFiber2d", 2, FC, E0, EC, FT, RY, EY, FYY, BY, "-rhox", 1.0, 200e6, 550e3, 0.01)
    ops.section("NDFiber", 1)
    for i in range(20):
        ops.fiber(-0.19 + 0.02 * i, 0.0, 0.4 * 0.02, 1)
    for y in (-0.15, 0.15):
        ops.fiber(y, 0.0, 1.26e-3, 2)
    ops.node(1, 0.0, 0.0)
    ops.node(2, 0.0, 0.0)
    ops.fix(1, 1, 1, 1)
    ops.element("zeroLengthSection", 1, 1, 2, 1)
    ops.timeSeries("Linear", 1)
    ops.pattern("Plain", 1, 1)
    ops.load(2, -300.0, 0.0, 40.0)
    ops.constraints("Transformation")
    ops.numberer("Plain")
    ops.system("FullGeneral")
    ops.test("NormUnbalance", 1e-6, 25)
    ops.algorithm("Newton")
    ops.integrator("LoadControl", 0.1)
    ops.analysis("Static")
    assert ops.analyze(10) == 0
    ops.loadConst("-time", 0.0)
    ops.timeSeries("Linear", 2)
    ops.pattern("Plain", 2, 2)
    ops.sp(2, 2, 0.006)
    ops.integrator("LoadControl", 1.0 / 300)
    assert ops.analyze(300) == 0
    s = ops.eleResponse(1, "section", "force")
    assert s[0] == pytest.approx(-300.0, abs=1e-3)
    assert s[1] == pytest.approx(40.0, abs=1e-3)
    assert s[2] > 100.0
    fsy = [ops.eleResponse(1, "section", "fiber", i, "state")[9] for i in range(20)]
    assert max(fsy) > FYY


# Save/restore: the second half of the history is repeated in a fresh process from the
# database, so every parameter and history variable must pass through sendSelf/recvSelf.
N1, N2 = 150, 150


def _history():
    rng = random.Random(11)
    return _walk(rng, 4e-4, N1 + N2), _walk(rng, 8e-4, N1 + N2)


def _restore_main(db):
    ops.wipe()
    ops.model("basic", "-ndm", 2, "-ndf", 3)
    ops.database("File", db)
    ops.restore(1)
    print("RESULT" + json.dumps(_run(N2)))


def test_save_and_restore_in_new_process(tmp_path):
    db = str(tmp_path / "db")
    _model(*_history(), options=("-softening", 2, "-rhox", 0.01, 200e6, 550e3, 0.01,
                                 "-dowel", 5.0e5, 300.0, "-dowelAxial",
                                 "-dowelSoft", 0.004, 0.2, "-crackSlip", 7.5, 0.55))
    _run(N1)
    ops.database("File", db)
    ops.save(1)
    a = _run(N2)
    p = subprocess.run([sys.executable, __file__, db], capture_output=True, text=True)
    lines = [x for x in p.stdout.splitlines() if x.startswith("RESULT")]
    assert lines, p.stdout + p.stderr
    b = json.loads(lines[0][6:])
    for ra, rb in zip(a, b):
        assert rb == pytest.approx(ra, rel=1e-6, abs=1e-6)


def test_invalid_data_is_rejected():
    ops.wipe()
    ops.model("basic", "-ndm", 2, "-ndf", 3)
    with pytest.raises(Exception):
        ops.nDMaterial("MCFTBeamFiber2d", 1, FC, 0.5 * FC / EC, EC, FT, RY, EY, FYY, BY)
    for options in (("-softening", 3), ("-dowel", -1.0, 1.0), ("-dowel", 1.0, 1.0, "-dowelAxial"),
                    ("-dowelSoft", 0.01, 0.2), ("-dowel", 1.0e5, 800.0, "-dowelSoft", 0.001, 0.2),
                    ("-crackSlip", 7.5, 0.55), ("-softening", 2, "-crackSlip", 30.0, 0.55)):
        with pytest.raises(Exception):
            ops.nDMaterial("MCFTBeamFiber2d", 1, FC, E0, EC, FT, RY, EY, FYY, BY, *options)


if __name__ == "__main__":
    _restore_main(sys.argv[1])
