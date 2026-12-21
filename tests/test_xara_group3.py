"""Verification tests for Xara Group 3 ports:
- 3D Solids: Brick02, TotalLagrangianFD8NodeBrick, TotalLagrangianFD20NodeBrick
- Shells: ShellANDeS, IGAShellMITC9
- 3D Frame Sections: ElasticFrame, FrameFiber, FrameSectionAdapter (classic sections)
- 3D Frame Elements: PrismFrame3d, ForceFrame3d, MixedFrame3d, ShearFrame3d, ExactFrame3d
"""
import math
import pytest
try:
    import opensees as ops
except ImportError:
    import openseespy.opensees as ops


# ---------------------------------------------------------------------------
# 1. 3D Solids: Brick02, TotalLagrangianFD8NodeBrick, TotalLagrangianFD20NodeBrick
# ---------------------------------------------------------------------------

def _make_unit_cube_8node(ele_type, E=1000.0, nu=0.25, rho=2.0):
    ops.wipe()
    ops.model("basic", "-ndm", 3, "-ndf", 3)
    coords = [
        (0.0, 0.0, 0.0), (1.0, 0.0, 0.0), (1.0, 1.0, 0.0), (0.0, 1.0, 0.0),
        (0.0, 0.0, 1.0), (1.0, 0.0, 1.0), (1.0, 1.0, 1.0), (0.0, 1.0, 1.0),
    ]
    for i, c in enumerate(coords, 1):
        ops.node(i, *c)
    ops.nDMaterial("ElasticIsotropic", 1, E, nu, rho)
    ops.element(ele_type, 1, 1, 2, 3, 4, 5, 6, 7, 8, 1)


def _make_unit_cube_20node(ele_type, E=1000.0, nu=0.0, rho=2.0):
    ops.wipe()
    ops.model("basic", "-ndm", 3, "-ndf", 3)
    # Standard OpenSees 20NodeBrick ordering
    coords = [
        # Corners 1..8
        (0.0, 0.0, 0.0), (1.0, 0.0, 0.0), (1.0, 1.0, 0.0), (0.0, 1.0, 0.0),
        (0.0, 0.0, 1.0), (1.0, 0.0, 1.0), (1.0, 1.0, 1.0), (0.0, 1.0, 1.0),
        # Bottom mid-edges 9..12 (1-2, 2-3, 3-4, 4-1)
        (0.5, 0.0, 0.0), (1.0, 0.5, 0.0), (0.5, 1.0, 0.0), (0.0, 0.5, 0.0),
        # Top mid-edges 13..16 (5-6, 6-7, 7-8, 8-5)
        (0.5, 0.0, 1.0), (1.0, 0.5, 1.0), (0.5, 1.0, 1.0), (0.0, 0.5, 1.0),
        # Vertical mid-edges 17..20 (1-5, 2-6, 3-7, 4-8)
        (0.0, 0.0, 0.5), (1.0, 0.0, 0.5), (1.0, 1.0, 0.5), (0.0, 1.0, 0.5),
    ]
    for i, c in enumerate(coords, 1):
        ops.node(i, *c)
    ops.nDMaterial("ElasticIsotropic", 1, E, nu, rho)
    ops.element(ele_type, 1, *range(1, 21), 1)
    return coords


def test_brick02_matches_stdbrick():
    E, nu, P = 2000.0, 0.25, 100.0
    results = {}
    for etype in ("stdBrick", "Brick02"):
        _make_unit_cube_8node(etype, E=E, nu=nu, rho=1.5)
        # Uniaxial tension along x with free lateral Poisson contraction
        ops.fix(1, 1, 1, 1)
        ops.fix(4, 1, 0, 1)
        ops.fix(5, 1, 1, 0)
        ops.fix(8, 1, 0, 0)

        ops.timeSeries("Linear", 1)
        ops.pattern("Plain", 1, 1)
        for n in (2, 3, 6, 7):
            ops.load(n, P / 4.0, 0.0, 0.0)

        ops.system("BandGeneral")
        ops.numberer("Plain")
        ops.constraints("Plain")
        ops.integrator("LoadControl", 1.0)
        ops.algorithm("Linear")
        ops.analysis("Static")
        assert ops.analyze(1) == 0

        ux = ops.nodeDisp(2, 1)
        uy = ops.nodeDisp(3, 2)
        uz = ops.nodeDisp(6, 3)
        stresses = ops.eleResponse(1, "stresses")
        results[etype] = (ux, uy, uz, stresses)

    # Exact uniaxial tension: ux = P/E, uy = uz = -nu*P/E
    ux_ex = P / E
    uy_ex = -nu * P / E
    for etype in ("stdBrick", "Brick02"):
        ux, uy, uz, stresses = results[etype]
        assert ux == pytest.approx(ux_ex, rel=1e-10)
        assert uy == pytest.approx(uy_ex, rel=1e-10)
        assert uz == pytest.approx(uy_ex, rel=1e-10)
        assert stresses[0] == pytest.approx(P, rel=1e-10)

    # Brick02 matches stdBrick to machine precision
    assert results["Brick02"][0] == pytest.approx(results["stdBrick"][0], rel=1e-12)
    assert results["Brick02"][1] == pytest.approx(results["stdBrick"][1], rel=1e-12)

    # Check Brick02 stressAtNodes response
    nodal_s = ops.eleResponse(1, "stressAtNodes")
    assert len(nodal_s) == 48
    assert nodal_s[0] == pytest.approx(P, rel=1e-8)


def _rotation_matrix(axis, angle):
    ax, ay, az = axis
    n = math.sqrt(ax * ax + ay * ay + az * az)
    ax, ay, az = ax / n, ay / n, az / n
    c, s = math.cos(angle), math.sin(angle)
    omc = 1.0 - c
    return [
        [c + ax * ax * omc, ax * ay * omc - az * s, ax * az * omc + ay * s],
        [ay * ax * omc + az * s, c + ay * ay * omc, ay * az * omc - ax * s],
        [az * ax * omc - ay * s, az * ay * omc + ax * s, c + az * az * omc],
    ]


def test_tl_8node_brick_rigid_rotation_and_finite_tension():
    # Part A: 45-degree 3D rigid body rotation must yield ZERO Green-Lagrange strain & force
    _make_unit_cube_8node("TotalLagrangianFD8NodeBrick", E=1000.0, nu=0.3)
    R = _rotation_matrix((1.0, 2.0, 3.0), math.radians(45.0))
    coords = [
        (0.0, 0.0, 0.0), (1.0, 0.0, 0.0), (1.0, 1.0, 0.0), (0.0, 1.0, 0.0),
        (0.0, 0.0, 1.0), (1.0, 0.0, 1.0), (1.0, 1.0, 1.0), (0.0, 1.0, 1.0),
    ]
    ops.timeSeries("Linear", 1)
    ops.pattern("Plain", 1, 1)
    for i, (x, y, z) in enumerate(coords, 1):
        xr = R[0][0] * x + R[0][1] * y + R[0][2] * z
        yr = R[1][0] * x + R[1][1] * y + R[1][2] * z
        zr = R[2][0] * x + R[2][1] * y + R[2][2] * z
        ops.sp(i, 1, xr - x)
        ops.sp(i, 2, yr - y)
        ops.sp(i, 3, zr - z)

    ops.system("BandGeneral")
    ops.numberer("Plain")
    ops.constraints("Penalty", 1e12, 1e12)
    ops.integrator("LoadControl", 1.0)
    ops.algorithm("Newton")
    ops.test("NormDispIncr", 1e-12, 10)
    ops.analysis("Static")
    assert ops.analyze(1) == 0

    forces = ops.eleResponse(1, "forces")
    stresses = ops.eleResponse(1, "stresses")
    assert max(abs(v) for v in forces) < 1e-7
    assert max(abs(v) for v in stresses) < 1e-7

    # Part B: Finite uniaxial tension (20% stretch, nu=0 -> exact Saint Venant-Kirchhoff)
    # E11 = 0.5*(lam^2 - 1), S11 = E*E11, nominal traction P11 = F11*S11 = lam*E*0.5*(lam^2 - 1)
    E = 1000.0
    lam = 1.2
    P_exact = lam * E * 0.5 * (lam * lam - 1.0)

    _make_unit_cube_8node("TotalLagrangianFD8NodeBrick", E=E, nu=0.0)
    for n in (1, 4, 5, 8):
        ops.fix(n, 1, 1, 1)
    for n in (2, 3, 6, 7):
        ops.fix(n, 0, 1, 1)

    ops.timeSeries("Linear", 1)
    ops.pattern("Plain", 1, 1)
    for n in (2, 3, 6, 7):
        ops.load(n, P_exact / 4.0, 0.0, 0.0)

    ops.system("BandGeneral")
    ops.numberer("Plain")
    ops.constraints("Plain")
    ops.integrator("LoadControl", 0.25)
    ops.algorithm("Newton")
    ops.test("NormUnbalance", 1e-11, 20)
    ops.analysis("Static")
    assert ops.analyze(4) == 0

    assert ops.nodeDisp(2, 1) == pytest.approx(lam - 1.0, rel=1e-9)
    stresses = ops.eleResponse(1, "stresses")
    S11_exact = E * 0.5 * (lam * lam - 1.0)
    assert stresses[0] == pytest.approx(S11_exact, rel=1e-9)


def test_tl_20node_brick_rigid_rotation_and_finite_tension():
    # Part A: 60-degree 3D rigid-body rotation -> zero stress
    coords = _make_unit_cube_20node("TotalLagrangianFD20NodeBrick", E=1000.0, nu=0.25)
    R = _rotation_matrix((2.0, -1.0, 1.0), math.radians(60.0))
    ops.timeSeries("Linear", 1)
    ops.pattern("Plain", 1, 1)
    for i, (x, y, z) in enumerate(coords, 1):
        xr = R[0][0] * x + R[0][1] * y + R[0][2] * z
        yr = R[1][0] * x + R[1][1] * y + R[1][2] * z
        zr = R[2][0] * x + R[2][1] * y + R[2][2] * z
        ops.sp(i, 1, xr - x)
        ops.sp(i, 2, yr - y)
        ops.sp(i, 3, zr - z)

    ops.system("BandGeneral")
    ops.numberer("Plain")
    ops.constraints("Penalty", 1e12, 1e12)
    ops.integrator("LoadControl", 1.0)
    ops.algorithm("Newton")
    ops.test("NormDispIncr", 1e-12, 10)
    ops.analysis("Static")
    assert ops.analyze(1) == 0
    assert max(abs(v) for v in ops.eleResponse(1, "forces")) < 1e-6

    # Part B: Finite uniaxial tension (15% stretch, nu=0 -> exact Saint Venant-Kirchhoff)
    E = 1000.0
    lam = 1.15
    S11_exact = E * 0.5 * (lam * lam - 1.0)
    P_exact = lam * S11_exact

    coords = _make_unit_cube_20node("TotalLagrangianFD20NodeBrick", E=E, nu=0.0)
    ops.timeSeries("Linear", 1)
    ops.pattern("Plain", 1, 1)
    for i, (x, y, z) in enumerate(coords, 1):
        if x == 0.0:
            ops.fix(i, 1, 1, 1)
        elif x == 1.0:
            ops.fix(i, 0, 1, 1)
            ops.sp(i, 1, lam - 1.0)
        else:
            ops.fix(i, 0, 1, 1)

    ops.system("BandGeneral")
    ops.numberer("Plain")
    ops.constraints("Transformation")
    ops.integrator("LoadControl", 0.5)
    ops.algorithm("Newton")
    ops.test("NormUnbalance", 1e-10, 20)
    ops.analysis("Static")
    assert ops.analyze(2) == 0

    # Mid-edge nodes at x=0.5 should displace to 0.5*(lam - 1)
    assert ops.nodeDisp(9, 1) == pytest.approx(0.5 * (lam - 1.0), rel=1e-9)
    # Total x-reaction on x=0 face must equal -P_exact
    ops.reactions()
    rx_total = sum(ops.nodeReaction(i, 1) for i, (x, y, z) in enumerate(coords, 1) if x == 0.0)
    assert rx_total == pytest.approx(-P_exact, rel=1e-8)


# ---------------------------------------------------------------------------
# 2. Shells: ShellANDeS and IGAShellMITC9
# ---------------------------------------------------------------------------

def test_shell_andes_membrane_and_bending():
    # Membrane patch test: 2-triangle unit square in XY plane under uniform tension
    E, nu, t, rho = 1000.0, 0.25, 0.1, 1.0
    sigma = 10.0
    F_total = sigma * t * 1.0

    ops.wipe()
    ops.model("basic", "-ndm", 3, "-ndf", 6)
    ops.node(1, 0.0, 0.0, 0.0)
    ops.node(2, 1.0, 0.0, 0.0)
    ops.node(3, 1.0, 1.0, 0.0)
    ops.node(4, 0.0, 1.0, 0.0)

    ops.element("ShellANDeS", 1, 1, 2, 3, t, E, nu, rho)
    ops.element("ShellANDeS", 2, 1, 3, 4, t, E, nu, rho)

    ops.fix(1, 1, 1, 1, 1, 1, 1)
    ops.fix(4, 1, 0, 1, 1, 1, 1)
    ops.fix(2, 0, 0, 1, 1, 1, 1)
    ops.fix(3, 0, 0, 1, 1, 1, 1)

    ops.timeSeries("Linear", 1)
    ops.pattern("Plain", 1, 1)
    ops.load(2, F_total / 2.0, 0.0, 0.0, 0.0, 0.0, 0.0)
    ops.load(3, F_total / 2.0, 0.0, 0.0, 0.0, 0.0, 0.0)

    ops.system("BandGeneral")
    ops.numberer("Plain")
    ops.constraints("Plain")
    ops.integrator("LoadControl", 1.0)
    ops.algorithm("Linear")
    ops.analysis("Static")
    assert ops.analyze(1) == 0

    assert ops.nodeDisp(2, 1) == pytest.approx(sigma / E, rel=1e-8)
    assert ops.nodeDisp(3, 1) == pytest.approx(sigma / E, rel=1e-8)
    assert ops.nodeDisp(4, 2) == pytest.approx(-nu * sigma / E, rel=1e-8)

    # Pure bending patch test: cantilevered square plate under uniform end moment M
    ops.wipe()
    ops.model("basic", "-ndm", 3, "-ndf", 6)
    L, b = 1.0, 1.0
    ops.node(1, 0.0, 0.0, 0.0)
    ops.node(2, L, 0.0, 0.0)
    ops.node(3, L, b, 0.0)
    ops.node(4, 0.0, b, 0.0)
    ops.element("ShellANDeS", 1, 1, 2, 3, t, E, 0.0, rho)
    ops.element("ShellANDeS", 2, 1, 3, 4, t, E, 0.0, rho)
    ops.fix(1, 1, 1, 1, 1, 1, 1)
    ops.fix(4, 1, 1, 1, 1, 1, 1)

    M = 1.0
    ops.timeSeries("Linear", 1)
    ops.pattern("Plain", 1, 1)
    # Moment about y-axis produces deflection in -z: w(L) = -M*L^2 / (2*D*b)
    ops.load(2, 0.0, 0.0, 0.0, 0.0, M / 2.0, 0.0)
    ops.load(3, 0.0, 0.0, 0.0, 0.0, M / 2.0, 0.0)

    ops.system("BandGeneral")
    ops.numberer("Plain")
    ops.constraints("Plain")
    ops.integrator("LoadControl", 1.0)
    ops.algorithm("Linear")
    ops.analysis("Static")
    assert ops.analyze(1) == 0

    D = E * t**3 / 12.0
    w_exact = -M * L * L / (2.0 * D * b)
    assert ops.nodeDisp(2, 3) == pytest.approx(w_exact, rel=1e-6)
    assert ops.nodeDisp(3, 3) == pytest.approx(w_exact, rel=1e-6)


def test_iga_shell_mitc9_membrane_and_bending():
    E, nu, t, rho = 1000.0, 0.25, 0.1, 1.0
    L = 2.0

    # Part A: Exact membrane uniaxial tension patch test
    sigma = 10.0
    F_total = sigma * t * L
    ops.wipe()
    ops.model("basic", "-ndm", 3, "-ndf", 6)
    tag = 1
    for j in range(3):
        for i in range(3):
            ops.node(tag, i * L / 2.0, j * L / 2.0, 0.0)
            tag += 1

    ops.section("ElasticMembranePlateSection", 1, E, nu, t, rho)
    ops.element("IGAShellMITC9", 1, 1, 2, 3, 4, 5, 6, 7, 8, 9, 1)

    # Fix x=0 edge in x, node 1 in y, all out-of-plane DOFs
    for n in range(1, 10):
        fx = 1 if n in (1, 4, 7) else 0
        fy = 1 if n == 1 else 0
        ops.fix(n, fx, fy, 1, 1, 1, 1)

    # Quadratic B-spline integrals along [0,L]: int B0 = L/3, int B1 = L/3, int B2 = L/3
    ops.timeSeries("Linear", 1)
    ops.pattern("Plain", 1, 1)
    for n in (3, 6, 9):
        ops.load(n, F_total / 3.0, 0.0, 0.0, 0.0, 0.0, 0.0)

    ops.system("BandGeneral")
    ops.numberer("Plain")
    ops.constraints("Plain")
    ops.integrator("LoadControl", 1.0)
    ops.algorithm("Linear")
    ops.analysis("Static")
    assert ops.analyze(1) == 0
    assert ops.nodeDisp(3, 1) == pytest.approx(sigma * L / E, rel=1e-8)
    assert ops.nodeDisp(6, 1) == pytest.approx(sigma * L / E, rel=1e-8)
    assert ops.nodeDisp(7, 2) == pytest.approx(-nu * sigma * L / E, rel=1e-8)

    # Part B: Exact pure-bending constant-curvature patch test (nu=0)
    ops.wipe()
    ops.model("basic", "-ndm", 3, "-ndf", 6)
    tag = 1
    for j in range(3):
        for i in range(3):
            ops.node(tag, i * L / 2.0, j * L / 2.0, 0.0)
            tag += 1
    ops.section("ElasticMembranePlateSection", 1, E, 0.0, t, rho)
    ops.element("IGAShellMITC9", 1, 1, 2, 3, 4, 5, 6, 7, 8, 9, 1)
    for n in (1, 4, 7):
        ops.fix(n, 1, 1, 1, 1, 1, 1)
    M_total = 1.0
    ops.timeSeries("Linear", 1)
    ops.pattern("Plain", 1, 1)
    for n in (3, 6, 9):
        ops.load(n, 0.0, 0.0, 0.0, 0.0, -M_total / 3.0, 0.0)
    ops.system("BandGeneral")
    ops.numberer("Plain")
    ops.constraints("Plain")
    ops.integrator("LoadControl", 1.0)
    ops.algorithm("Linear")
    ops.analysis("Static")
    assert ops.analyze(1) == 0
    D0 = E * t**3 / 12.0
    w_exact = M_total * L**2 / (2.0 * D0 * L)
    assert ops.nodeDisp(6, 3) == pytest.approx(w_exact, rel=1e-5)

    # Part C: Transverse cantilever tip load benchmark vs ShellMITC9
    def _run_tip_load(ele_type):
        ops.wipe()
        ops.model("basic", "-ndm", 3, "-ndf", 6)
        if ele_type == "IGAShellMITC9":
            t_id = 1
            for j in range(3):
                for i in range(3):
                    ops.node(t_id, i * L / 2.0, j * L / 2.0, 0.0)
                    t_id += 1
            ops.section("ElasticMembranePlateSection", 1, E, nu, t, rho)
            ops.element("IGAShellMITC9", 1, 1, 2, 3, 4, 5, 6, 7, 8, 9, 1)
            for n in (1, 4, 7):
                ops.fix(n, 1, 1, 1, 1, 1, 1)
            ops.timeSeries("Linear", 1)
            ops.pattern("Plain", 1, 1)
            for n in (3, 6, 9):
                ops.load(n, 0.0, 0.0, 1.0 / 3.0, 0.0, 0.0, 0.0)
            tip_node = 6
        else:
            # ShellMITC9 standard node ordering: 4 corners, 4 mid-edges, 1 center
            mitc9_coords = [
                (0.0, 0.0, 0.0), (L, 0.0, 0.0), (L, L, 0.0), (0.0, L, 0.0),
                (L / 2.0, 0.0, 0.0), (L, L / 2.0, 0.0), (L / 2.0, L, 0.0), (0.0, L / 2.0, 0.0),
                (L / 2.0, L / 2.0, 0.0),
            ]
            for idx, c in enumerate(mitc9_coords, 1):
                ops.node(idx, *c)
            ops.section("ElasticMembranePlateSection", 1, E, nu, t, rho)
            ops.element("ShellMITC9", 1, 1, 2, 3, 4, 5, 6, 7, 8, 9, 1)
            for n in (1, 8, 4):
                ops.fix(n, 1, 1, 1, 1, 1, 1)
            ops.timeSeries("Linear", 1)
            ops.pattern("Plain", 1, 1)
            ops.load(2, 0.0, 0.0, 1.0 / 6.0, 0.0, 0.0, 0.0)
            ops.load(6, 0.0, 0.0, 4.0 / 6.0, 0.0, 0.0, 0.0)
            ops.load(3, 0.0, 0.0, 1.0 / 6.0, 0.0, 0.0, 0.0)
            tip_node = 6
        ops.system("BandGeneral")
        ops.numberer("Plain")
        ops.constraints("Plain")
        ops.integrator("LoadControl", 1.0)
        ops.algorithm("Linear")
        ops.analysis("Static")
        assert ops.analyze(1) == 0
        return ops.nodeDisp(tip_node, 3)

    w_iga = _run_tip_load("IGAShellMITC9")
    w_mitc9 = _run_tip_load("ShellMITC9")
    assert w_iga > 0.0
    assert w_iga == pytest.approx(w_mitc9, rel=0.08)

    # Part D: Optional NURBS weights parsing (-weights)
    ops.wipe()
    ops.model("basic", "-ndm", 3, "-ndf", 6)
    tag = 1
    for j in range(3):
        for i in range(3):
            ops.node(tag, i * 1.0, j * 1.0, 0.0)
            tag += 1
    ops.section("ElasticMembranePlateSection", 1, E, 0.0, t, rho)
    ops.element(
        "IGAShellMITC9", 1, 1, 2, 3, 4, 5, 6, 7, 8, 9, 1,
        "-weights", 1.0, 0.9, 1.0, 0.9, 0.85, 0.9, 1.0, 0.9, 1.0,
    )
    for n in (1, 4, 7):
        ops.fix(n, 1, 1, 1, 1, 1, 1)
    ops.timeSeries("Linear", 1)
    ops.pattern("Plain", 1, 1)
    ops.load(6, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0)
    ops.system("BandGeneral")
    ops.numberer("Plain")
    ops.constraints("Plain")
    ops.integrator("LoadControl", 1.0)
    ops.algorithm("Linear")
    ops.analysis("Static")
    assert ops.analyze(1) == 0
    assert ops.nodeDisp(6, 3) > 0.0


# ---------------------------------------------------------------------------
# 3. 3D Frame Sections & New 3D Frame Elements
# ---------------------------------------------------------------------------

def _setup_cantilever_model(L=4.0, E=200e3, G=80e3, A=0.2, Iz=0.01, Iy=0.005, J=0.008,
                            Ay=0.16, Az=0.16, section_kind="ElasticFrame", transf="Linear"):
    ops.wipe()
    ops.model("basic", "-ndm", 3, "-ndf", 6)
    ops.node(1, 0.0, 0.0, 0.0)
    ops.node(2, L, 0.0, 0.0)
    ops.fix(1, 1, 1, 1, 1, 1, 1)
    ops.geomTransf(transf, 1, 0.0, 0.0, 1.0)

    if section_kind == "ElasticFrame":
        ops.section("ElasticFrame", 1, E, A, Iz, Iy, G, J, "-Ay", Ay, "-Az", Az, "-mass", 0.5)
    elif section_kind == "ClassicElastic":
        ops.section("Elastic", 1, E, A, Iz, Iy, G, J)
    elif section_kind == "FrameFiber":
        # 4x4 rectangular cross-section b=0.4 (z), h=0.5 (y) => A=0.2, Iz=b*h^3/12, Iy=h*b^3/12
        ops.uniaxialMaterial("Elastic", 1, E)
        ny, nz = 8, 8
        h, b = 0.5, 0.4
        dy, dz = h / ny, b / nz
        dA = dy * dz
        args = ["FrameFiber", 1, "-GJ", G * J, "-GAy", G * Ay, "-GAz", G * Az, "-mass", 0.5]
        for iy in range(ny):
            y = -0.5 * h + (iy + 0.5) * dy
            for iz in range(nz):
                z = -0.5 * b + (iz + 0.5) * dz
                args.extend(["-fiber", y, z, dA, 1])
        ops.section(*args)


@pytest.mark.parametrize("section_kind", ["ElasticFrame", "ClassicElastic", "FrameFiber"])
def test_prism_frame3d_cantilever_and_release(section_kind):
    L, E, G, A, Iz, Iy, J, Ay, Az = 4.0, 200e3, 80e3, 0.2, 0.01, 0.005, 0.008, 0.16, 0.16
    _setup_cantilever_model(L, E, G, A, Iz, Iy, J, Ay, Az, section_kind=section_kind)

    # ClassicElastic has no shear area so test Euler-Bernoulli (-shear 0) for ClassicElastic,
    # and Timoshenko (-shear 1) for ElasticFrame / FrameFiber
    shear_flag = 0 if section_kind == "ClassicElastic" else 1
    ops.element("PrismFrame3d", 1, 1, 2, 1, 1, "-shear", shear_flag)

    Px, Py, Pz, Tx = 100.0, 10.0, 5.0, 20.0
    ops.timeSeries("Linear", 1)
    ops.pattern("Plain", 1, 1)
    ops.load(2, Px, Py, Pz, Tx, 0.0, 0.0)

    ops.system("BandGeneral")
    ops.numberer("Plain")
    ops.constraints("Plain")
    ops.integrator("LoadControl", 1.0)
    ops.algorithm("Linear")
    ops.analysis("Static")
    assert ops.analyze(1) == 0

    if section_kind == "FrameFiber":
        # Exact fiber moments of inertia for 8x8 discretization of 0.5 x 0.4 rectangle
        h, b, ny, nz = 0.5, 0.4, 8, 8
        dy, dz = h / ny, b / nz
        Iz_eff = sum(((-0.5 * h + (iy + 0.5) * dy) ** 2) * dy * dz for iy in range(ny) for iz in range(nz))
        Iy_eff = sum(((-0.5 * b + (iz + 0.5) * dz) ** 2) * dy * dz for iy in range(ny) for iz in range(nz))
    else:
        Iz_eff, Iy_eff = Iz, Iy

    ux_ex = Px * L / (E * A)
    uy_ex = Py * L**3 / (3.0 * E * Iz_eff) + (Py * L / (G * Ay) if shear_flag else 0.0)
    uz_ex = Pz * L**3 / (3.0 * E * Iy_eff) + (Pz * L / (G * Az) if shear_flag else 0.0)
    rx_ex = Tx * L / (G * J)

    assert ops.nodeDisp(2, 1) == pytest.approx(ux_ex, rel=1e-6)
    assert ops.nodeDisp(2, 2) == pytest.approx(uy_ex, rel=1e-6)
    assert ops.nodeDisp(2, 3) == pytest.approx(uz_ex, rel=1e-6)
    assert ops.nodeDisp(2, 4) == pytest.approx(rx_ex, rel=1e-6)

    # Test moment release at end I (-releasez 1) on a propped cantilever
    if section_kind == "ElasticFrame":
        ops.wipe()
        ops.model("basic", "-ndm", 3, "-ndf", 6)
        ops.node(1, 0.0, 0.0, 0.0)
        ops.node(2, L, 0.0, 0.0)
        ops.fix(1, 1, 1, 1, 1, 1, 1)
        ops.fix(2, 0, 1, 1, 0, 0, 0)
        ops.geomTransf("Linear", 1, 0.0, 0.0, 1.0)
        ops.section("ElasticFrame", 1, E, A, Iz, Iy, G, J)
        ops.element("PrismFrame3d", 1, 1, 2, 1, 1, "-releasez", 1, "-shear", 0)
        ops.timeSeries("Linear", 1)
        ops.pattern("Plain", 1, 1)
        ops.load(2, 0.0, 0.0, 0.0, 0.0, 0.0, 50.0)
        ops.system("BandGeneral")
        ops.numberer("Plain")
        ops.constraints("Plain")
        ops.integrator("LoadControl", 1.0)
        ops.algorithm("Linear")
        ops.analysis("Static")
        assert ops.analyze(1) == 0
        # Simply-supported beam (hinge at I, roller at J) under end moment Mz at J: theta_J = Mz*L/(3*E*Iz)
        assert ops.nodeDisp(2, 6) == pytest.approx(50.0 * L / (3.0 * E * Iz), rel=1e-6)


@pytest.mark.parametrize("shear_flag", [0, 1])
def test_force_frame3d_euler_and_shear(shear_flag):
    L, E, G, A, Iz, Iy, J, Ay, Az = 4.0, 200e3, 80e3, 0.2, 0.01, 0.005, 0.008, 0.16, 0.16
    _setup_cantilever_model(L, E, G, A, Iz, Iy, J, Ay, Az, section_kind="ElasticFrame")
    ops.beamIntegration("Lobatto", 1, 1, 5)
    ops.element("ForceFrame3d", 1, 1, 2, 1, 1, "-shear", shear_flag)

    Py, Pz, Tx = 12.0, 6.0, 15.0
    ops.timeSeries("Linear", 1)
    ops.pattern("Plain", 1, 1)
    ops.load(2, 0.0, Py, Pz, Tx, 0.0, 0.0)

    ops.system("BandGeneral")
    ops.numberer("Plain")
    ops.constraints("Plain")
    ops.integrator("LoadControl", 1.0)
    ops.algorithm("Newton")
    ops.test("NormUnbalance", 1e-10, 10)
    ops.analysis("Static")
    assert ops.analyze(1) == 0

    uy_ex = Py * L**3 / (3.0 * E * Iz) + (Py * L / (G * Ay) if shear_flag else 0.0)
    uz_ex = Pz * L**3 / (3.0 * E * Iy) + (Pz * L / (G * Az) if shear_flag else 0.0)
    rx_ex = Tx * L / (G * J)

    assert ops.nodeDisp(2, 2) == pytest.approx(uy_ex, rel=1e-6)
    assert ops.nodeDisp(2, 3) == pytest.approx(uz_ex, rel=1e-6)
    assert ops.nodeDisp(2, 4) == pytest.approx(rx_ex, rel=1e-6)


def test_mixed_frame3d_cantilever():
    L, E, G, A, Iz, Iy, J = 4.0, 200e3, 80e3, 0.2, 0.01, 0.005, 0.008
    _setup_cantilever_model(L, E, G, A, Iz, Iy, J, section_kind="ElasticFrame")
    ops.beamIntegration("Lobatto", 1, 1, 5)
    ops.element("MixedFrame3d", 1, 1, 2, 1, 1, "-geom", 0)

    Px, Py, Pz, Tx = 80.0, 10.0, 5.0, 20.0
    ops.timeSeries("Linear", 1)
    ops.pattern("Plain", 1, 1)
    ops.load(2, Px, Py, Pz, Tx, 0.0, 0.0)

    ops.system("BandGeneral")
    ops.numberer("Plain")
    ops.constraints("Plain")
    ops.integrator("LoadControl", 1.0)
    ops.algorithm("Newton")
    ops.test("NormUnbalance", 1e-10, 15)
    ops.analysis("Static")
    assert ops.analyze(1) == 0

    assert ops.nodeDisp(2, 1) == pytest.approx(Px * L / (E * A), rel=1e-6)
    assert ops.nodeDisp(2, 2) == pytest.approx(Py * L**3 / (3.0 * E * Iz), rel=1e-6)
    assert ops.nodeDisp(2, 3) == pytest.approx(Pz * L**3 / (3.0 * E * Iy), rel=1e-6)
    assert ops.nodeDisp(2, 4) == pytest.approx(Tx * L / (G * J), rel=1e-6)

    # Also verify internal geometric nonlinearity (-geom 1) captures bowing foreshortening
    _setup_cantilever_model(L, E, G, A, Iz, Iy, J, section_kind="ElasticFrame")
    ops.beamIntegration("Lobatto", 1, 1, 5)
    ops.element("MixedFrame3d", 1, 1, 2, 1, 1, "-geom", 1)
    ops.timeSeries("Linear", 1)
    ops.pattern("Plain", 1, 1)
    ops.load(2, Px, Py, Pz, Tx, 0.0, 0.0)
    ops.system("BandGeneral")
    ops.numberer("Plain")
    ops.constraints("Plain")
    ops.integrator("LoadControl", 1.0)
    ops.algorithm("Newton")
    ops.test("NormUnbalance", 1e-10, 15)
    ops.analysis("Static")
    assert ops.analyze(1) == 0
    assert ops.nodeDisp(2, 1) < Px * L / (E * A) - 1e-4


def test_shear_frame3d_3node_timoshenko():
    # 3-node quadratic ShearFrame3d (2 Gauss points -> exact for linear moment / quadratic disp)
    L, E, G, A, Iz, Iy, J, Ay, Az = 4.0, 200e3, 80e3, 0.2, 0.01, 0.005, 0.008, 0.16, 0.16
    ops.wipe()
    ops.model("basic", "-ndm", 3, "-ndf", 6)
    ops.node(1, 0.0, 0.0, 0.0)
    ops.node(2, 0.5 * L, 0.0, 0.0)
    ops.node(3, L, 0.0, 0.0)
    ops.fix(1, 1, 1, 1, 1, 1, 1)
    ops.geomTransf("Linear", 1, 0.0, 0.0, 1.0)
    ops.section("ElasticFrame", 1, E, A, Iz, Iy, G, J, "-Ay", Ay, "-Az", Az)
    ops.element("ShearFrame3d", 1, 1, 2, 3, 1, 1)

    Py = 10.0
    ops.timeSeries("Linear", 1)
    ops.pattern("Plain", 1, 1)
    ops.load(3, 0.0, Py, 0.0, 0.0, 0.0, 0.0)

    ops.system("BandGeneral")
    ops.numberer("Plain")
    ops.constraints("Plain")
    ops.integrator("LoadControl", 1.0)
    ops.algorithm("Newton")
    ops.test("NormUnbalance", 1e-10, 10)
    ops.analysis("Static")
    assert ops.analyze(1) == 0

    uy_ex = Py * L**3 / (3.0 * E * Iz) + Py * L / (G * Ay)
    assert ops.nodeDisp(3, 2) == pytest.approx(uy_ex, rel=1e-4)


def test_exact_frame3d_cantilever_rollup():
    """Classic Simo-Vu-Quoc pure-bending roll-up:
    A 3D cantilever of length L loaded with end moment M = 2*pi*E*Iz/L curls
    into a full closed circle, returning the tip to (0, 0, 0)!
    """
    L = 10.0
    E, G = 1.0e4, 5.0e3
    A, Iz, Iy, J = 1.0, 1.0, 1.0, 1.0
    nele = 8
    # Use 3-node quadratic ExactFrame3d elements (2*nele + 1 nodes)
    n_nodes = 2 * nele + 1

    ops.wipe()
    ops.model("basic", "-ndm", 3, "-ndf", 6)
    for i in range(n_nodes):
        ops.node(i + 1, L * i / (n_nodes - 1), 0.0, 0.0)
    ops.fix(1, 1, 1, 1, 1, 1, 1)

    ops.geomTransf("Linear", 1, 0.0, 0.0, 1.0)
    ops.section("ElasticFrame", 1, E, A, Iz, Iy, G, J, "-Ay", A, "-Az", A)
    for e in range(nele):
        n1 = 2 * e + 1
        ops.element("ExactFrame3d", e + 1, n1, n1 + 1, n1 + 2, 1, 1)

    M_circle = 2.0 * math.pi * E * Iz / L
    ops.timeSeries("Linear", 1)
    ops.pattern("Plain", 1, 1)
    ops.load(n_nodes, 0.0, 0.0, 0.0, 0.0, 0.0, M_circle)

    nsteps = 20
    ops.system("BandGeneral")
    ops.numberer("RCM")
    ops.constraints("Plain")
    ops.integrator("LoadControl", 1.0 / nsteps)
    ops.algorithm("Newton")
    ops.test("NormUnbalance", 1e-8, 30)
    ops.analysis("Static")
    assert ops.analyze(nsteps) == 0

    # At M = 2*pi*EI/L, tip at x=L returns to (0, 0, 0) => ux = -L, uy = 0, uz = 0
    ux = ops.nodeDisp(n_nodes, 1)
    uy = ops.nodeDisp(n_nodes, 2)
    uz = ops.nodeDisp(n_nodes, 3)
    assert ux == pytest.approx(-L, abs=1e-2)
    assert uy == pytest.approx(0.0, abs=1e-2)
    assert uz == pytest.approx(0.0, abs=1e-6)
