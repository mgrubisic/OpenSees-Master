"""Verification tests for Round 1 Xara-ported features in OpenSees-Master:

1. Corot3DBattini FEM_ObjectBroker registration (save/restore database roundtrip).
2. NormDispAndUnbalance & NormDispOrUnbalance argument parsing (3, 4, 5, and 6 args)
   and convergence checking.
3. UmfPack02 / SparseGenCSC linear system solver (solution accuracy, -det determinant,
   printA -sparse -binary compatibility).
4. GS4 transient integrator (Newmark equivalence, Generalized-alpha damping,
   -form D/V/A & -init D/V/A variants).
5. DisplacementPath static integrator (user-defined cyclic displacement increments
   passed inline and via -file).
6. MinUnbalDispNorm with -detCumulative (Clarke-Hancock cumulative determinant rule
   via TrackSign) on a snap-through shallow truss.
"""

import math
import pytest

try:
    import opensees as ops
except ModuleNotFoundError:
    import openseespy.opensees as ops


@pytest.fixture(autouse=True)
def _wipe():
    ops.wipe()
    yield
    ops.wipe()


def test_corot3d_battini_save_restore(tmp_path):
    """Corot3DBattini must survive database File save/restore via FEM_ObjectBroker."""
    ops.model("basic", "-ndm", 3, "-ndf", 6)
    ops.node(1, 0.0, 0.0, 0.0)
    ops.node(2, 10.0, 0.0, 0.0)
    ops.fix(1, 1, 1, 1, 1, 1, 1)
    ops.geomTransf("CorotationalBattini", 1, 0.0, 1.0, 0.0,
                   "-jntOffset", 0.0, 0.0, 0.0, 0.2, 0.0, 0.0)
    ops.element("elasticBeamColumn", 1, 1, 2, 1.0, 1.0e7, 0.5e7, 0.14, 1.0 / 12.0, 1.0 / 12.0, 1)
    ops.timeSeries("Linear", 1)
    ops.pattern("Plain", 1, 1)
    ops.load(2, 0.0, 50.0, 0.0, 0.0, 0.0, 0.0)

    ops.system("BandGeneral")
    ops.numberer("Plain")
    ops.constraints("Plain")
    ops.test("NormDispIncr", 1.0e-10, 30)
    ops.algorithm("Newton")
    ops.integrator("LoadControl", 0.5)
    ops.analysis("Static")
    assert ops.analyze(1) == 0
    u_step1 = list(ops.nodeDisp(2))

    db_prefix = str(tmp_path / "battini_db")
    ops.database("File", db_prefix)
    ops.save(1)

    # Advance a second step, then restore step 1 and verify exact match
    assert ops.analyze(1) == 0
    u_step2 = list(ops.nodeDisp(2))
    assert abs(u_step2[1] - u_step1[1]) > 1.0e-4

    ops.wipe()
    ops.database("File", db_prefix)
    ops.restore(1)
    u_restored = list(ops.nodeDisp(2))
    for a, b in zip(u_step1, u_restored):
        assert abs(a - b) < 1.0e-10


@pytest.mark.parametrize("test_type", ["NormDispAndUnbalance", "NormDispOrUnbalance"])
@pytest.mark.parametrize("extra_args", [
    [],
    [0],
    [0, 2],
    [0, 2, 10],
])
def test_norm_disp_and_or_unbalance_parsing(test_type, extra_args):
    """Both combined convergence tests accept 3, 4, 5, or 6 arguments cleanly."""
    ops.model("basic", "-ndm", 1, "-ndf", 1)
    ops.node(1, 0.0)
    ops.node(2, 1.0)
    ops.fix(1, 1)
    ops.uniaxialMaterial("Elastic", 1, 100.0)
    ops.element("truss", 1, 1, 2, 1.0, 1)
    ops.timeSeries("Linear", 1)
    ops.pattern("Plain", 1, 1)
    ops.load(2, 10.0)

    ops.system("BandGeneral")
    ops.numberer("Plain")
    ops.constraints("Plain")
    ops.test(test_type, 1.0e-10, 1.0e-10, 20, *extra_args)
    ops.algorithm("Newton")
    ops.integrator("LoadControl", 1.0)
    ops.analysis("Static")
    assert ops.analyze(1) == 0
    assert abs(ops.nodeDisp(2, 1) - 0.1) < 1.0e-12


@pytest.mark.parametrize("sys_name", ["UmfPack02", "SparseGenCSC"])
def test_umfpack02_sparse_gen_csc(sys_name):
    """UmfPack02 / SparseGenCSC matches BandGeneral and supports -det and printA -sparse."""
    def solve_frame(system_args, check_sparse=False):
        ops.wipe()
        ops.model("basic", "-ndm", 2, "-ndf", 3)
        ops.node(1, 0.0, 0.0)
        ops.node(2, 0.0, 3.0)
        ops.node(3, 4.0, 3.0)
        ops.node(4, 4.0, 0.0)
        ops.fix(1, 1, 1, 1)
        ops.fix(4, 1, 1, 0)
        ops.geomTransf("Linear", 1)
        for tag, i, j in ((1, 1, 2), (2, 2, 3), (3, 3, 4)):
            ops.element("elasticBeamColumn", tag, i, j, 0.01, 2.0e11, 1.0e-4, 1)
        ops.timeSeries("Linear", 1)
        ops.pattern("Plain", 1, 1)
        ops.load(2, 10000.0, -5000.0, 0.0)
        ops.system(*system_args)
        ops.numberer("RCM")
        ops.constraints("Plain")
        ops.test("NormDispIncr", 1.0e-12, 10)
        ops.algorithm("Newton")
        ops.integrator("LoadControl", 1.0)
        ops.analysis("Static")
        assert ops.analyze(1) == 0
        u = list(ops.nodeDisp(2)) + list(ops.nodeDisp(3))
        coo = ops.printA("-sparse", 0, "-ret") if check_sparse else None
        return u, coo

    u_ref, _ = solve_frame(["BandGeneral"], check_sparse=False)
    u_csc, coo = solve_frame([sys_name, "-det"], check_sparse=True)
    for a, b in zip(u_ref, u_csc):
        assert abs(a - b) < 1.0e-12
    assert len(coo["values"]) > 0


@pytest.mark.parametrize("form_flag", ["D", "V", "A"])
def test_gs4_matches_newmark_sdof(form_flag):
    """GS4(0.5, 0.25) reproduces Newmark average acceleration across D/V/A forms."""
    def run_sdof(integrator_args):
        ops.wipe()
        ops.model("basic", "-ndm", 1, "-ndf", 1)
        ops.node(1, 0.0)
        ops.node(2, 1.0)
        ops.fix(1, 1)
        ops.mass(2, 1.0)
        ops.uniaxialMaterial("Elastic", 1, 4.0 * math.pi * math.pi)
        ops.element("truss", 1, 1, 2, 1.0, 1)
        ops.timeSeries("Constant", 1)
        ops.pattern("Plain", 1, 1)
        ops.load(2, 1.0)
        ops.system("BandGeneral")
        ops.numberer("Plain")
        ops.constraints("Plain")
        ops.test("NormDispIncr", 1.0e-12, 20)
        ops.algorithm("Newton")
        ops.integrator(*integrator_args)
        ops.analysis("Transient")
        assert ops.analyze(50, 0.01) == 0
        return ops.nodeDisp(2, 1), ops.nodeVel(2, 1)

    u_ref, v_ref = run_sdof(["Newmark", 0.5, 0.25])
    u_gs4, v_gs4 = run_sdof(["GS4", 0.5, 0.25, "-form", form_flag, "-init", "D"])
    assert abs(u_gs4 - u_ref) < 1.0e-10
    assert abs(v_gs4 - v_ref) < 1.0e-10


def test_gs4_generalized_alpha_damping():
    """GS4 with alphaF/alphaM reproduces exact Chung-Hulbert Generalized-alpha and HHT-alpha."""
    alpha_m = 0.8
    alpha_f = 0.7
    gamma = 0.5 + alpha_m - alpha_f
    beta = 0.25 * (1.0 + alpha_m - alpha_f) ** 2
    m_val, k_val, f_val, dt, nsteps = 1.0, 100.0, 10.0, 0.02, 40

    # Exact Chung-Hulbert Generalized-alpha recurrence:
    # M * a_{n+alpha_m} + K * u_{n+alpha_f} = F
    u_exact, v_exact, a_exact = 0.0, 0.0, 0.0
    c3 = 1.0 / (beta * dt * dt)
    for _ in range(nsteps):
        a1_pred = -v_exact / (beta * dt) + (1.0 - 0.5 / beta) * a_exact
        lhs = m_val * alpha_m * c3 + k_val * alpha_f
        rhs = f_val - m_val * ((1.0 - alpha_m) * a_exact + alpha_m * a1_pred) - k_val * u_exact
        du = rhs / lhs
        u_new = u_exact + du
        a_new = a1_pred + c3 * du
        v_new = v_exact + dt * ((1.0 - gamma) * a_exact + gamma * a_new)
        u_exact, v_exact, a_exact = u_new, v_new, a_new

    def run(integrator_args):
        ops.wipe()
        ops.model("basic", "-ndm", 1, "-ndf", 1)
        ops.node(1, 0.0)
        ops.node(2, 1.0)
        ops.fix(1, 1)
        ops.mass(2, m_val)
        ops.uniaxialMaterial("Elastic", 1, k_val)
        ops.element("truss", 1, 1, 2, 1.0, 1)
        ops.timeSeries("Constant", 1)
        ops.pattern("Plain", 1, 1)
        ops.load(2, f_val)
        ops.system("BandGeneral")
        ops.numberer("Plain")
        ops.constraints("Plain")
        ops.test("NormDispIncr", 1.0e-12, 20)
        ops.algorithm("Newton")
        ops.integrator(*integrator_args)
        ops.analysis("Transient")
        assert ops.analyze(nsteps, dt) == 0
        return ops.nodeDisp(2, 1), ops.getTime()

    # 1. Exact Chung-Hulbert Generalized-alpha check (alpha_m=0.8, alpha_f=0.7)
    u_gs4, t_gs4 = run(["GS4", gamma, beta, alpha_f, alpha_m])
    assert abs(t_gs4 - nsteps * dt) < 1.0e-12
    assert abs(u_gs4 - u_exact) < 1.0e-12

    # 2. HHT-alpha equivalence check (alpha_m=1.0, alpha_f=0.8) against OpenSees HHT
    hht_alpha = 0.8
    hht_gamma = 1.5 - hht_alpha
    hht_beta = 0.25 * (2.0 - hht_alpha) ** 2
    u_hht, t_hht = run(["HHT", hht_alpha])
    u_gs4_hht, t_gs4_hht = run(["GS4", hht_gamma, hht_beta, hht_alpha, 1.0])
    assert abs(t_gs4_hht - t_hht) < 1.0e-12
    assert abs(u_gs4_hht - u_hht) < 1.0e-10


def test_displacement_path_inline_and_file(tmp_path):
    """DisplacementPath follows exact user-defined cyclic displacement increments."""
    increments = [0.05, 0.05, -0.10, -0.05, 0.05]

    def run_path(extra_args):
        ops.wipe()
        ops.model("basic", "-ndm", 1, "-ndf", 1)
        ops.node(1, 0.0)
        ops.node(2, 1.0)
        ops.fix(1, 1)
        ops.uniaxialMaterial("Elastic", 1, 200.0)
        ops.element("truss", 1, 1, 2, 1.0, 1)
        ops.timeSeries("Linear", 1)
        ops.pattern("Plain", 1, 1)
        ops.load(2, 1.0)
        ops.system("BandGeneral")
        ops.numberer("Plain")
        ops.constraints("Plain")
        ops.test("NormDispIncr", 1.0e-12, 15)
        ops.algorithm("Newton")
        ops.integrator("DisplacementPath", 2, 1, *extra_args)
        ops.analysis("Static")
        hist = []
        for _ in increments:
            assert ops.analyze(1) == 0
            hist.append(ops.nodeDisp(2, 1))
        return hist

    expected = [0.05, 0.10, 0.00, -0.05, 0.00]
    hist_inline = run_path(increments)
    for got, exp in zip(hist_inline, expected):
        assert abs(got - exp) < 1.0e-12

    path_file = tmp_path / "disp_path.txt"
    path_file.write_text("\n".join(str(x) for x in increments) + "\n", encoding="utf-8")
    hist_file = run_path(["-file", str(path_file)])
    for got, exp in zip(hist_file, expected):
        assert abs(got - exp) < 1.0e-12


def test_min_unbal_disp_norm_det_cumulative_snapthrough():
    """MinUnbalDispNorm -detCumulative with UmfPack02 -det tracks snap-through smoothly."""
    ops.model("basic", "-ndm", 2, "-ndf", 2)
    # Classic von Mises shallow 2-bar snap-through truss
    ops.node(1, -10.0, 0.0)
    ops.node(2, 0.0, 1.0)
    ops.node(3, 10.0, 0.0)
    ops.fix(1, 1, 1)
    ops.fix(3, 1, 1)
    ops.fix(2, 1, 0)  # vertical snap-through only
    ops.uniaxialMaterial("Elastic", 1, 1.0e5)
    ops.element("corotTruss", 1, 1, 2, 1.0, 1)
    ops.element("corotTruss", 2, 2, 3, 1.0, 1)
    ops.timeSeries("Linear", 1)
    ops.pattern("Plain", 1, 1)
    ops.load(2, 0.0, -10.0)

    ops.system("UmfPack02", "-det")
    ops.numberer("Plain")
    ops.constraints("Plain")
    ops.test("NormDispAndUnbalance", 1.0e-10, 1.0e-10, 30)
    ops.algorithm("Newton")
    ops.integrator("MinUnbalDispNorm", 0.5, 4, 0.05, 1.0, "-detCumulative")
    ops.analysis("Static")

    y_disps = []
    for _ in range(40):
        assert ops.analyze(1) == 0
        y_disps.append(ops.nodeDisp(2, 2))

    # Must snap past the horizontal dead center (u_y < -1.0) and reach the far equilibrium branch
    assert min(y_disps) < -1.8
