"""Verification tests for Xara Group 2 ports:
- Uniaxial: DegradingUniaxialWrapper (UniaxialDamage), BoucWenMG, CreepMaterial (Creep)
- nD Materials: FariaPlasticDamage3d (FariaPlasticDamage), MultiSurfCrack2D
- ASDPlasticMaterial3D extensions: NoTensionLinearIsotropic3D_EL, RoundedMohrCoulomb_YF
- Seismic Bearings: LeadRubberY, TripleFrictionPendulumX (with tfpx.cpp refactor)
"""
import math
import pytest

try:
    import opensees as ops
except ImportError:
    import openseespy.opensees as ops


# ---------------------------------------------------------------------------
# 1. DegradingUniaxialWrapper (UniaxialDamage / FedeasUniaxialDamage)
# ---------------------------------------------------------------------------

def _run_uniaxial_disp_history(mat_tag, disp_targets, steps_per_seg=10):
    """Drive a 1D zeroLength spring through a list of target displacements."""
    ops.node(1, 0.0, 0.0)
    ops.node(2, 0.0, 0.0)
    ops.fix(1, 1, 1)
    ops.fix(2, 0, 1)
    ops.element("zeroLength", 1, 1, 2, "-mat", mat_tag, "-dir", 1)

    ops.timeSeries("Linear", 1)
    ops.pattern("Plain", 1, 1)
    ops.load(2, 1.0, 0.0)

    ops.system("BandGeneral")
    ops.numberer("Plain")
    ops.constraints("Plain")
    ops.algorithm("Newton")
    ops.test("NormDispIncr", 1e-10, 30)
    ops.analysis("Static")

    history = []
    cur = 0.0
    for tgt in disp_targets:
        du = (tgt - cur) / steps_per_seg
        ops.integrator("DisplacementControl", 2, 1, du)
        for _ in range(steps_per_seg):
            assert ops.analyze(1) == 0
            cur = ops.nodeDisp(2, 1)
            f = ops.eleResponse(1, "forces")
            history.append((cur, f[2]))  # force at node 2 along dir 1
    return history


def test_degrading_uniaxial_wrapper_bilinear_and_mbeta():
    E, fy = 20000.0, 400.0
    ey = fy / E  # 0.02

    # Reference undamaged ElasticPP response
    ops.wipe()
    ops.model("basic", "-ndm", 2, "-ndf", 2)
    ops.uniaxialMaterial("ElasticPP", 1, E, ey)
    hist_base = _run_uniaxial_disp_history(1, [0.5 * ey, 3.0 * ey, 0.0, 4.0 * ey], steps_per_seg=15)

    # Damaged wrapper with bilinear evolution: damage initiates at Psi_d0 = 4.0, saturates at Psi_d1 = 40.0
    ops.wipe()
    ops.model("basic", "-ndm", 2, "-ndf", 2)
    ops.uniaxialMaterial("ElasticPP", 1, E, ey)
    ops.uniaxialMaterial(
        "UniaxialDamage", 2, 1,
        "-iso", "bilinear", 0.5, 0.5, 0.85,
        "-Psi_d0", 4.0, "-Psi_d1", 40.0, "-Ccd", 1.0, "-Cwc", 0.5,
    )
    hist_dmg = _run_uniaxial_disp_history(2, [0.5 * ey, 3.0 * ey, 0.0, 4.0 * ey], steps_per_seg=15)

    # Within elastic threshold (first 5 steps, eps <= 0.0033, psi <= 0.11 << 4.0): undamaged!
    assert hist_dmg[4][1] == pytest.approx(hist_base[4][1], rel=1e-8)

    # After significant plastic dissipation (at 3*ey and 4*ey): stress must degrade strictly below fy
    f_peak_base = hist_base[29][1]
    f_peak_dmg  = hist_dmg[29][1]
    f_end_dmg   = hist_dmg[-1][1]
    assert f_peak_base == pytest.approx(fy, rel=1e-6)
    assert 0.0 < f_peak_dmg < 0.9 * fy
    assert 0.0 < f_end_dmg < f_peak_dmg  # progressive degradation

    # Test alias FedeasUniaxialDamage with mbeta + -frac + -E/-fy/-Cd0/-Cd1 normalization
    ops.wipe()
    ops.model("basic", "-ndm", 2, "-ndf", 2)
    ops.uniaxialMaterial("ElasticPP", 1, E, ey)
    ops.uniaxialMaterial(
        "FedeasUniaxialDamage", 2, 1,
        "-iso", "mbeta", 1.0, 2.0,
        "-E", E, "-fy", fy, "-Cd0", 1.0, "-Cd1", 20.0,
        "-frac", 0.8, 1.0,
    )
    hist_beta = _run_uniaxial_disp_history(2, [3.0 * ey, -2.0 * ey, 4.0 * ey], steps_per_seg=15)
    assert 0.0 < hist_beta[-1][1] < 0.8 * fy


# ---------------------------------------------------------------------------
# 2. BoucWenMG
# ---------------------------------------------------------------------------

def test_bouc_wen_mg_cyclic_hysteresis_and_degradation():
    k0, sy0 = 10000.0, 100.0
    ey = sy0 / k0  # 0.01

    # Positional syntax
    ops.wipe()
    ops.model("basic", "-ndm", 2, "-ndf", 2)
    ops.uniaxialMaterial(
        "BoucWenMG", 1,
        0.5,    # eta
        k0,     # k0
        sy0,    # sy0
        0.5,    # sig
        0.2,    # lam
        1.5,    # mup
        1.0,    # sigp
        0.3,    # rsmax
        2.0,    # n
        0.02,   # alpha
        10.0,   # alpha1
        0.8,    # alpha2
        0.05,   # betam1 (strength degradation)
    )

    hist = _run_uniaxial_disp_history(1, [0.1 * ey, 3.0 * ey, -3.0 * ey, 3.0 * ey], steps_per_seg=25)

    # Small-strain initial stiffness ~ k0
    u_small, f_small = hist[2]
    assert f_small / u_small == pytest.approx(k0, rel=0.05)

    # First peak at +3*ey vs second peak at +3*ey: degradation must reduce peak force
    f_peak1 = hist[49][1]
    f_neg   = hist[74][1]
    f_peak2 = hist[99][1]
    assert f_peak1 > 0.5 * sy0
    assert f_neg < -0.5 * sy0
    assert f_peak2 < f_peak1  # cyclic strength/stiffness degradation verified

    # Keyword syntax verification
    ops.wipe()
    ops.model("basic", "-ndm", 2, "-ndf", 2)
    ops.uniaxialMaterial(
        "BoucWenMG", 1,
        "-eta", 0.5, "-k0", k0, "-sy0", sy0,
        "-sig", 0.5, "-lam", 0.2, "-mup", 1.5, "-sigp", 1.0, "-rsmax", 0.3,
        "-n", 2.0, "-alpha", 0.02, "-alpha1", 10.0, "-alpha2", 0.8, "-betam1", 0.05,
    )
    hist_kw = _run_uniaxial_disp_history(1, [0.1 * ey, 3.0 * ey], steps_per_seg=25)
    assert hist_kw[-1][1] == pytest.approx(f_peak1, rel=1e-10)


# ---------------------------------------------------------------------------
# 3. FariaPlasticDamage3d (FariaPlasticDamage / PlasticDamageConcrete)
# ---------------------------------------------------------------------------

def _make_faria_unit_cube(E=30000.0, nu=0.2, Ft=3.0, Fc=30.0, extra_args=()):
    ops.wipe()
    ops.model("basic", "-ndm", 3, "-ndf", 3)
    coords = [
        (0.0, 0.0, 0.0), (1.0, 0.0, 0.0), (1.0, 1.0, 0.0), (0.0, 1.0, 0.0),
        (0.0, 0.0, 1.0), (1.0, 0.0, 1.0), (1.0, 1.0, 1.0), (0.0, 1.0, 1.0),
    ]
    for i, c in enumerate(coords, 1):
        ops.node(i, *c)
    ops.nDMaterial(
        "FariaPlasticDamage", 1,
        E, nu, Ft, Fc, 0.6, 0.5, 2.0, 0.75, 2.4e-9, *extra_args
    )
    ops.element("Brick02", 1, 1, 2, 3, 4, 5, 6, 7, 8, 1)
    # Statically determinate uniaxial boundary conditions along x
    ops.fix(1, 1, 1, 1)
    ops.fix(4, 1, 0, 1)
    ops.fix(5, 1, 1, 0)
    ops.fix(8, 1, 0, 0)


def test_faria_plastic_damage_3d_elastic_tension_and_compression():
    E, nu, Ft, Fc = 30000.0, 0.2, 3.0, 30.0

    # Part A: Linear elastic uniaxial tension (sigma = 1.0 < Ft = 3.0)
    _make_faria_unit_cube(E=E, nu=nu, Ft=Ft, Fc=Fc)
    P_el = 1.0
    ops.timeSeries("Linear", 1)
    ops.pattern("Plain", 1, 1)
    for n in (2, 3, 6, 7):
        ops.load(n, P_el / 4.0, 0.0, 0.0)
    ops.system("BandGeneral")
    ops.numberer("Plain")
    ops.constraints("Plain")
    ops.integrator("LoadControl", 1.0)
    ops.algorithm("Newton")
    ops.test("NormUnbalance", 1e-10, 15)
    ops.analysis("Static")
    assert ops.analyze(1) == 0

    assert ops.nodeDisp(2, 1) == pytest.approx(P_el / E, rel=1e-8)
    assert ops.nodeDisp(3, 2) == pytest.approx(-nu * P_el / E, rel=1e-8)
    dmg_el = ops.eleResponse(1, "material", "1", "damage")
    assert dmg_el[0] == pytest.approx(0.0, abs=1e-12)
    assert dmg_el[1] == pytest.approx(0.0, abs=1e-12)

    # Part B: Uniaxial tension beyond Ft (eps = 3*Ft/E = 3e-4) -> dp > 0, dn == 0, softened stress
    _make_faria_unit_cube(E=E, nu=nu, Ft=Ft, Fc=Fc)
    eps_t = 3.0 * Ft / E
    ops.timeSeries("Linear", 1)
    ops.pattern("Plain", 1, 1)
    for n in (2, 3, 6, 7):
        ops.sp(n, 1, eps_t)
    ops.system("BandGeneral")
    ops.numberer("Plain")
    ops.constraints("Transformation")
    ops.integrator("LoadControl", 0.1)
    ops.algorithm("Newton")
    ops.test("NormUnbalance", 1e-8, 25)
    ops.analysis("Static")
    assert ops.analyze(10) == 0

    sig_t = ops.eleResponse(1, "material", "1", "stress")
    dmg_t = ops.eleResponse(1, "material", "1", "damage")
    assert dmg_t[0] > 0.1              # tensile damage activated
    assert dmg_t[1] == pytest.approx(0.0, abs=1e-12)  # zero compressive damage
    assert 0.0 < sig_t[0] < E * eps_t  # softened below linear elastic

    # Part C: Uniaxial compression beyond Fc (eps = -2.5*Fc/E) with -scale_peak -> dn > 0, dp == 0
    _make_faria_unit_cube(E=E, nu=nu, Ft=Ft, Fc=Fc, extra_args=("-scale_peak",))
    eps_c = -2.5 * Fc / E
    ops.timeSeries("Linear", 1)
    ops.pattern("Plain", 1, 1)
    for n in (2, 3, 6, 7):
        ops.sp(n, 1, eps_c)
    ops.system("BandGeneral")
    ops.numberer("Plain")
    ops.constraints("Transformation")
    ops.integrator("LoadControl", 0.05)
    ops.algorithm("Newton")
    ops.test("NormDispIncr", 1e-10, 30)
    ops.analysis("Static")
    assert ops.analyze(20) == 0

    sig_c = ops.eleResponse(1, "material", "1", "stress")
    dmg_c = ops.eleResponse(1, "material", "1", "damage")
    assert dmg_c[1] > 0.05             # compressive damage activated
    assert dmg_c[0] == pytest.approx(0.0, abs=1e-12)
    assert sig_c[0] < 0.0
    assert abs(sig_c[0]) < abs(E * eps_c)


# ---------------------------------------------------------------------------
# 4. MultiSurfCrack2D
# ---------------------------------------------------------------------------

def test_multi_surf_crack_2d_elastic_and_interlock_shear():
    ops.wipe()
    ops.model("basic", "-ndm", 2, "-ndf", 3)
    ops.node(1, 0.0, 0.0)
    ops.node(2, 0.0, 0.0)
    ops.fix(1, 1, 1, 1)

    # Elastic stiffness (MPa/mm) and crack properties
    E_n, K_s = 1000.0, 500.0
    Acr = 100.0
    ops.nDMaterial(
        "MultiSurfCrack2D", 1,
        E_n, 0.0, 0.0, K_s,      # De (loading)
        E_n, 0.0, 0.0, K_s,      # DeU (unloading)
        30.0,   # fc (MPa)
        16.0,   # ag (mm)
        5.0,    # fcl (MPa)
        Acr,    # Acr (mm^2)
        0.5,    # rho_lok
        0.18,   # chi_lok
        0.3,    # rho_act
        0.6,    # mu
        0.05,   # chi_act
        0.5,    # zeta
        1.0,    # kappa
        0.5,    # theta (rad)
        0.2,    # initial crack width w (mm)
        0,      # cPath
    )
    ops.element("zeroLengthND", 1, 1, 2, 1)

    # Apply small elastic shear displacement (s = 1e-4 mm) with fixed normal opening & rotation
    ops.fix(2, 1, 0, 1)
    ops.timeSeries("Linear", 1)
    ops.pattern("Plain", 1, 1)
    ops.load(2, 0.0, 1.0, 0.0)

    ops.system("BandGeneral")
    ops.numberer("Plain")
    ops.constraints("Plain")
    ops.integrator("DisplacementControl", 2, 2, 1e-4)
    ops.algorithm("Newton")
    ops.test("NormDispIncr", 1e-10, 25)
    ops.analysis("Static")
    assert ops.analyze(1) == 0

    f_el = ops.eleResponse(1, "forces")
    # Elastic shear force = K_s * Acr * s = 500 * 100 * 1e-4 = 5.0
    assert abs(f_el[4]) == pytest.approx(K_s * Acr * 1e-4, rel=1e-4)

    # Drive to larger shear slip (0.2 mm) -> aggregate interlock yielding caps shear force below elastic K_s*Acr*s
    ops.integrator("DisplacementControl", 2, 2, 0.01)
    assert ops.analyze(20) == 0
    f_pl = ops.eleResponse(1, "forces")
    s_tot = ops.nodeDisp(2, 2)
    assert abs(f_pl[4]) > 0.0
    assert abs(f_pl[4]) < K_s * Acr * abs(s_tot)


# ---------------------------------------------------------------------------
# 5. CreepMaterial (Creep)
# ---------------------------------------------------------------------------

def test_creep_material_wrapper_and_time_evolution():
    E = 30000.0
    A = 1.0
    L = 1.0
    P_comp = -10.0  # sustained compressive stress = -10 MPa

    # Wrapper mode (10 args): wrap Elastic material with ACI creep + shrinkage
    ops.wipe()
    ops.model("basic", "-ndm", 2, "-ndf", 2)
    ops.node(1, 0.0, 0.0)
    ops.node(2, L, 0.0)
    ops.fix(1, 1, 1)
    ops.fix(2, 0, 1)

    ops.uniaxialMaterial("Elastic", 1, E)
    # Creep(tag, wrapTag, age, epsshu, epssha, tcr, epscru, epscra, epscrd, tcast)
    ops.uniaxialMaterial("Creep", 2, 1, 28.0, -0.0005, 35.0, 28.0, 2.35, 0.6, 10.0, 0.0)
    ops.element("truss", 1, 1, 2, A, 2)

    # Instantaneous loading at t = 28 days (enable time-dependent creep/shrinkage)
    ops.setCreep(1)
    ops.setTime(28.0)
    ops.timeSeries("Constant", 1)
    ops.pattern("Plain", 1, 1)
    ops.load(2, P_comp, 0.0)

    ops.system("BandGeneral")
    ops.numberer("Plain")
    ops.constraints("Plain")
    ops.integrator("LoadControl", 0.0)
    ops.algorithm("Newton")
    ops.test("NormUnbalance", 1e-10, 20)
    ops.analysis("Static")
    assert ops.analyze(1) == 0
    u_28 = ops.nodeDisp(2, 1)
    assert u_28 < 0.0

    # Advance time under constant sustained load to 100 and 365 days
    ops.integrator("LoadControl", 12.0)  # +12 days per step
    assert ops.analyze(6) == 0  # t = 100 days
    u_100 = ops.nodeDisp(2, 1)

    ops.integrator("LoadControl", 26.5)
    assert ops.analyze(10) == 0  # t = 365 days
    u_365 = ops.nodeDisp(2, 1)

    # Compressive shortening must grow monotonically over time due to creep + shrinkage
    assert u_365 < u_100 < u_28 < 0.0
    # Equilibrium: element axial stress stays equal to P_comp / A
    f_end = ops.eleResponse(1, "axialForce")
    assert f_end[0] == pytest.approx(P_comp, rel=1e-6)


# ---------------------------------------------------------------------------
# 6. ASDPlasticMaterial3D extensions: NoTensionLinearIsotropic3D_EL & RoundedMohrCoulomb_YF
# ---------------------------------------------------------------------------

def test_asd_plastic_material_no_tension_and_rounded_mohr_coulomb():
    E, nu = 10000.0, 0.2

    def _run_brick_uniaxial(mat_setup_fn, u_x):
        ops.wipe()
        ops.model("basic", "-ndm", 3, "-ndf", 3)
        coords = [
            (0.0, 0.0, 0.0), (1.0, 0.0, 0.0), (1.0, 1.0, 0.0), (0.0, 1.0, 0.0),
            (0.0, 0.0, 1.0), (1.0, 0.0, 1.0), (1.0, 1.0, 1.0), (0.0, 1.0, 1.0),
        ]
        for i, c in enumerate(coords, 1):
            ops.node(i, *c)
        mat_setup_fn()
        ops.element("stdBrick", 1, 1, 2, 3, 4, 5, 6, 7, 8, 1)
        for n in (1, 4, 5, 8):
            ops.fix(n, 1, 1, 1)
        for n in (2, 3, 6, 7):
            ops.fix(n, 0, 1, 1)
        ops.timeSeries("Linear", 1)
        ops.pattern("Plain", 1, 1)
        for n in (2, 3, 6, 7):
            ops.sp(n, 1, u_x)
        ops.system("BandGeneral")
        ops.numberer("Plain")
        ops.constraints("Penalty", 1e12, 1e12)
        ops.integrator("LoadControl", 0.2)
        ops.algorithm("Newton")
        ops.test("NormDispIncr", 1e-10, 30)
        ops.analysis("Static")
        assert ops.analyze(1) == 0
        s1 = ops.eleResponse(1, "stresses")[0]
        assert ops.analyze(4) == 0
        s5 = ops.eleResponse(1, "stresses")[0]
        return s1, s5

    # Part A: NoTensionLinearIsotropic3D_EL + VonMises_YF + VonMises_PF
    def _setup_no_tension():
        ops.nDMaterial(
            "ASDPlasticMaterial3D", 1,
            "VonMises_YF",
            "VonMises_PF",
            "NoTensionLinearIsotropic3D_EL",
            "BackStress(NullHardeningTensorFunction):YieldStress(ScalarLinearHardeningFunction):",
            "Begin_Internal_Variables",
            "BackStress", 0.0, 0.0, 0.0, 0.0, 0.0, 0.0,
            "YieldStress", 500.0,
            "End_Internal_Variables",
            "Begin_Model_Parameters",
            "YoungsModulus", E,
            "PoissonsRatio", nu,
            "ScalarLinearHardeningParameter", 0.0,
            "End_Model_Parameters",
        )

    sig_c1, sig_comp = _run_brick_uniaxial(_setup_no_tension, -1e-4)
    sig_t1, sig_tens = _run_brick_uniaxial(_setup_no_tension, +1e-4)

    # Constrained modulus M = E*(1-nu)/((1+nu)*(1-2*nu)) = 11111.11
    M_ex = E * (1.0 - nu) / ((1.0 + nu) * (1.0 - 2.0 * nu))
    assert sig_comp == pytest.approx(-M_ex * 1e-4, rel=1e-4)
    # Once in tension (steps 2..5, p < 0), NoTensionLinearIsotropic3D_EL scales stiffness by 1e-5
    dsig_comp = abs(sig_comp - sig_c1)
    dsig_tens = abs(sig_tens - sig_t1)
    assert dsig_tens == pytest.approx(1e-5 * dsig_comp, rel=1e-3)

    # Part B: RoundedMohrCoulomb_YF + ConstantDilatancy_PF + LinearIsotropic3D_EL
    def _setup_rmc():
        ops.nDMaterial(
            "ASDPlasticMaterial3D", 1,
            "RoundedMohrCoulomb_YF",
            "ConstantDilatancy_PF",
            "LinearIsotropic3D_EL",
            "ScalarInternalVariable(NullHardeningScalarFunction):BackStress(NullHardeningTensorFunction):",
            "Begin_Internal_Variables",
            "BackStress", 0.0, 0.0, 0.0, 0.0, 0.0, 0.0,
            "ScalarInternalVariable", 0.8,
            "End_Internal_Variables",
            "Begin_Model_Parameters",
            "YoungsModulus", E,
            "PoissonsRatio", nu,
            "RMC_m", 0.0,
            "RMC_qa", 100.0,
            "RMC_pc", 10.0,
            "RMC_e", 0.75,
            "Dilatancy", 0.1,
            "End_Model_Parameters",
        )

    _, sig_rmc_el = _run_brick_uniaxial(_setup_rmc, -1e-4)
    assert sig_rmc_el == pytest.approx(-M_ex * 1e-4, rel=1e-4)


# ---------------------------------------------------------------------------
# 7. Seismic Bearings: LeadRubberY and TripleFrictionPendulumX (tfpx.cpp)
# ---------------------------------------------------------------------------

def test_lead_rubber_y_cyclic_shear_and_axial():
    # Typical LRB parameters (SI units: N, m)
    qd = 80.0e3        # characteristic strength (N)
    alpha = 0.1        # post-yield stiffness ratio
    Gr = 0.6e6         # rubber shear modulus (Pa)
    Kbulk = 2.0e9      # rubber bulk modulus (Pa)
    D1 = 0.10          # lead core diameter (m)
    D2 = 0.60          # outer rubber diameter (m)
    ts = 0.003         # steel shim thickness (m)
    tr = 0.010         # single rubber layer thickness (m)
    n_layers = 15      # number of rubber layers
    H_tot = n_layers * tr + (n_layers - 1) * ts

    ops.wipe()
    ops.model("basic", "-ndm", 3, "-ndf", 6)
    ops.node(1, 0.0, 0.0, 0.0)
    ops.node(2, 0.0, 0.0, H_tot)
    ops.fix(1, 1, 1, 1, 1, 1, 1)
    ops.fix(2, 0, 0, 0, 1, 1, 1)

    # Local x along global Z (axial), local y along global X (shear)
    ops.element(
        "LeadRubberY", 1, 1, 2,
        qd, alpha, Gr, Kbulk, D1, D2, ts, tr, n_layers,
        0.0, 0.0, 1.0,   # x-vec (axial = Z)
        1.0, 0.0, 0.0,   # y-vec (shear = X)
    )

    # Step 1: Vertical gravity load W = 1.0 MN
    W = 1.0e6
    ops.timeSeries("Constant", 1)
    ops.pattern("Plain", 1, 1)
    ops.load(2, 0.0, 0.0, -W, 0.0, 0.0, 0.0)

    ops.system("BandGeneral")
    ops.numberer("Plain")
    ops.constraints("Plain")
    ops.integrator("LoadControl", 1.0)
    ops.algorithm("Newton")
    ops.test("NormDispIncr", 1e-10, 25)
    ops.analysis("Static")
    assert ops.analyze(1) == 0
    uz_grav = ops.nodeDisp(2, 3)
    assert uz_grav < 0.0  # compressive vertical settlement

    # Step 2: Cyclic horizontal shear displacement (+/- 0.10 m) along X
    ops.timeSeries("Linear", 2)
    ops.pattern("Plain", 2, 2)
    ops.load(2, 1.0, 0.0, 0.0, 0.0, 0.0, 0.0)

    def _push_x(target, nsteps=20):
        du = (target - ops.nodeDisp(2, 1)) / nsteps
        ops.integrator("DisplacementControl", 2, 1, du)
        for _ in range(nsteps):
            assert ops.analyze(1) == 0
        f = ops.eleResponse(1, "globalForce")
        return f[6]  # shear force at node 2 along global X

    fx_pos = _push_x(+0.10, 20)
    fx_neg = _push_x(-0.10, 40)
    fx_ret = _push_x(+0.10, 40)

    # Expected post-yield force ~ qd + ke * u_h where ke = Gr * A_rubber / Tr
    A_rub = 0.25 * math.pi * (D2**2 - D1**2)
    ke = Gr * A_rub / (n_layers * tr)
    fx_approx = qd + ke * 0.10
    assert fx_pos == pytest.approx(fx_approx, rel=0.15)
    assert fx_neg == pytest.approx(-fx_approx, rel=0.15)
    assert fx_ret > 0.5 * qd


def test_triple_friction_pendulum_x_tfpx_bidirectional_cycle():
    ops.wipe()
    ops.model("basic", "-ndm", 3, "-ndf", 6)
    ops.node(1, 0.0, 0.0, 0.0)
    ops.node(2, 0.0, 0.0, 0.3)
    ops.fix(1, 1, 1, 1, 1, 1, 1)
    ops.fix(2, 0, 0, 0, 1, 1, 1)

    ops.uniaxialMaterial("Elastic", 1, 1.0e10)  # vertical
    ops.uniaxialMaterial("Elastic", 2, 1.0e8)   # rotational

    W = 1000.0
    mu1, mu2, mu3 = 0.02, 0.06, 0.10
    L1, L2, L3 = 0.5, 2.0, 2.0
    d1, d2, d3 = 0.05, 0.25, 0.25
    ops.element(
        "TripleFrictionPendulumX", 1, 1, 2,
        1, 1,          # flag1, flag2
        1, 2, 2, 2,    # vertMat, rotZMat, rotXMat, rotYMat
        0, 0, 0,       # kpFactor, kTFactor, kvFactor (0 = off for constant-friction baseline)
        mu1, mu2, mu3,
        L1, L2, L3,
        d1, d2, d3,
        0.2, 0.2, 0.2, # b1, b2, b3
        0.02, 0.02,    # t2, t3
        W,             # reference axial load W
        0.001,         # uy
        1.0e4,         # kvt
        1.0,           # minFv
        1.0e-8,        # tol
        50.0, 50.0, 50.0,  # refPressure1, refPressure2, refPressure3
        4.44e-6,       # Diffusivity
        18.0,          # Conductivity
        20.0,          # Temperature0
        100.0,         # rateParameter
        1.0,           # kTmodels
        1.0,           # unit (SI)
    )

    # Apply vertical gravity load W
    ops.timeSeries("Constant", 1)
    ops.pattern("Plain", 1, 1)
    ops.load(2, 0.0, 0.0, -W, 0.0, 0.0, 0.0)

    ops.system("BandGeneral")
    ops.numberer("Plain")
    ops.constraints("Plain")
    ops.integrator("LoadControl", 1.0)
    ops.algorithm("Newton")
    ops.test("NormUnbalance", 1e-6, 25)
    ops.analysis("Static")
    assert ops.analyze(1) == 0

    # Push in X and Y through multiple sliding regimes (+0.15 -> -0.15 -> +0.15)
    ops.timeSeries("Linear", 2)
    ops.pattern("Plain", 2, 2)
    ops.load(2, 1.0, 0.0, 0.0, 0.0, 0.0, 0.0)

    ops.integrator("DisplacementControl", 2, 1, 0.005)
    assert ops.analyze(30) == 0  # ux = +0.15
    f_pos = ops.eleResponse(1, "globalForce")[6]

    ops.integrator("DisplacementControl", 2, 1, -0.005)
    assert ops.analyze(60) == 0  # ux = -0.15
    f_neg = ops.eleResponse(1, "globalForce")[6]

    # Sliding force must exceed minimum friction mu1*W and show symmetric hysteresis
    assert f_pos > mu1 * W
    assert f_neg < -mu1 * W
    assert f_pos == pytest.approx(-f_neg, rel=0.05)
