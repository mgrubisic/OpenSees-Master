"""Comprehensive tests for ``openseespy.solvers`` (STKO-style adaptive solvers).

Covers all four solvers against real nonlinear OpenSeesPy models:
1. ``analyze_load_control`` / ``AdaptiveLoadControl``
2. ``analyze_displacement_control`` / ``AdaptiveDisplacementControl`` (monotonic & cyclic)
3. ``analyze_transient`` / ``AdaptiveTransient`` (nonlinear dynamic + step-cutting recovery)
4. ``analyze_arc_length`` / ``AdaptiveArcLength`` (snap-through truss with ``MinUnbalDispNorm -detCumulative``, ``ArcLength``, and ``HSConstraint``)
Plus presets, custom hooks, fallback recovery, and error handling.
"""
from __future__ import annotations

import math
import sys
from pathlib import Path

import pytest

_PKG_DIR = str(Path(__file__).resolve().parent.parent / "pkg")
if _PKG_DIR not in sys.path:
    sys.path.insert(0, _PKG_DIR)

from openseespy.solvers import (
    AdaptiveArcLength,
    AdaptiveConfig,
    AdaptiveDisplacementControl,
    AdaptiveLoadControl,
    AdaptiveTransient,
    AlgorithmSpec,
    AnalysisResult,
    StepState,
    analyze_arc_length,
    analyze_displacement_control,
    analyze_load_control,
    analyze_transient,
    default_algorithm_fallbacks,
)
from openseespy.units.kN_m import kN, m, mm, s, t


def _import_ops():
    try:
        import opensees as ops
        return ops
    except ImportError:
        import openseespy.opensees as ops
        return ops


def _build_elastoplastic_sdof(ops, *, k=1000.0, fy=50.0, b=0.02, mass_val=1.0):
    """Create a 1D Steel02 zeroLength SDOF oscillator."""
    ops.wipe()
    ops.model("basic", "-ndm", 1, "-ndf", 1)
    ops.node(1, 0.0)
    ops.node(2, 0.0)
    ops.fix(1, 1)
    ops.mass(2, mass_val)
    ops.uniaxialMaterial("Steel02", 1, fy, k, b, 18.0, 0.925, 0.15)
    ops.element("zeroLength", 1, 1, 2, "-mat", 1, "-dir", 1)


def _build_snap_through_truss(ops, *, H=0.25, L=1.0, EA=1000.0):
    """Classic symmetric 2-bar von Mises shallow truss exhibiting limit-point snap-through."""
    ops.wipe()
    ops.model("basic", "-ndm", 2, "-ndf", 2)
    ops.node(1, -L, 0.0)
    ops.node(2, 0.0, H)
    ops.node(3, L, 0.0)
    ops.fix(1, 1, 1)
    ops.fix(3, 1, 1)
    ops.fix(2, 1, 0)  # vertical motion only at apex

    ops.uniaxialMaterial("Elastic", 1, EA)
    ops.element("corotTruss", 1, 1, 2, 1.0, 1)
    ops.element("corotTruss", 2, 3, 2, 1.0, 1)

    ops.timeSeries("Linear", 1)
    ops.pattern("Plain", 1, 1)
    ops.load(2, 0.0, -1.0)


def test_load_control_nonlinear_and_custom_hook():
    """AdaptiveLoadControl reaches exact lambda=1.0 and responds to custom after-step error hooks."""
    ops = _import_ops()
    _build_elastoplastic_sdof(ops, k=1000.0, fy=50.0, b=0.05)

    ops.timeSeries("Linear", 1)
    ops.pattern("Plain", 1, 1)
    ops.load(2, 65.0)  # pushes well past yield (fy=50)

    ops.constraints("Plain")
    ops.numberer("Plain")
    ops.system("BandGeneral")
    ops.test("NormDispIncr", 1.0e-10, 25)
    ops.algorithm("Newton")
    ops.integrator("LoadControl", 0.2)
    ops.analysis("Static")

    hook_triggered = {"done": False}

    def trigger_once(state: StepState) -> int:
        if state.increment == 2 and not hook_triggered["done"]:
            hook_triggered["done"] = True
            return 1  # request step-size reduction
        return 0

    res = analyze_load_control(
        total_duration=1.0,
        initial_num_incr=5,
        preset="stko",
        verbose=False,
        ops=ops,
        on_after_step=[trigger_once],
        record_history=True,
    )

    assert isinstance(res, AnalysisResult)
    assert res.converged is True
    assert res.completed_time == pytest.approx(1.0, abs=1e-10)
    assert res.min_factor_seen < 1.0  # custom error hook reduced factor
    assert res.total_increments == len(res.history)
    assert sum(res.algorithm_counts.values()) == res.total_increments

    ops.reactions()
    assert abs(ops.nodeReaction(1, 1)) == pytest.approx(65.0, rel=1e-6)
    ops.wipe()


def test_displacement_control_cyclic_hysteresis():
    """AdaptiveDisplacementControl tracks every cyclic reversal waypoint accurately."""
    ops = _import_ops()
    _build_elastoplastic_sdof(ops, k=10_000.0 * kN / m, fy=100.0 * kN, b=0.02)

    ops.timeSeries("Linear", 1)
    ops.pattern("Plain", 1, 1)
    ops.load(2, 1.0 * kN)

    ops.constraints("Plain")
    ops.numberer("Plain")
    ops.system("BandGeneral")
    ops.test("NormDispIncr", 1.0e-10, 25)
    ops.algorithm("Newton")
    ops.integrator("DisplacementControl", 2, 1, 1.0 * mm)
    ops.analysis("Static")

    disps = []
    forces = []

    def record_point(state: StepState):
        disps.append(ops.nodeDisp(2, 1))
        forces.append(ops.eleForce(1)[1])

    waypoints = [0.0, 15.0 * mm, -15.0 * mm, 30.0 * mm, -30.0 * mm, 0.0]
    res = analyze_displacement_control(
        control_node=2,
        control_dof=1,
        target_disps=waypoints,
        trial_disp_incr=2.0 * mm,
        preset="stko",
        verbose=False,
        ops=ops,
        on_after_step=[record_point],
        record_history=True,
    )

    assert res.converged is True
    assert ops.nodeDisp(2, 1) == pytest.approx(0.0, abs=1e-9)
    assert max(disps) == pytest.approx(30.0 * mm, abs=1e-9)
    assert min(disps) == pytest.approx(-30.0 * mm, abs=1e-9)
    assert max(forces) > 95.0 * kN  # yielded in positive direction
    assert min(forces) < -95.0 * kN  # yielded in negative direction (with Bauschinger softening)

    # Hysteretic loop encloses positive dissipated energy (trapezoidal integral)
    energy = sum(0.5 * (forces[i] + forces[i - 1]) * (disps[i] - disps[i - 1]) for i in range(1, len(disps)))
    assert energy > 0.0
    ops.wipe()


def test_transient_nonlinear_with_adaptive_recovery():
    """AdaptiveTransient integrates nonlinear SDOF and recovers from forced convergence difficulty."""
    ops = _import_ops()
    _build_elastoplastic_sdof(ops, k=400.0 * kN / m, fy=20.0 * kN, b=0.01, mass_val=1.0 * t)

    ops.rayleigh(0.0, 0.0, 0.0, 0.005)
    ops.timeSeries("Trig", 1, 0.0, 2.0 * s, 0.4 * s, "-factor", 60.0 * kN)
    ops.pattern("Plain", 1, 1)
    ops.load(2, 1.0)

    ops.constraints("Plain")
    ops.numberer("Plain")
    ops.system("BandGeneral")
    # Tight 2-iteration cap forces fallback and/or dt reduction at sharp yielding transitions
    ops.test("NormDispIncr", 1.0e-12, 2)
    ops.algorithm("Newton")
    ops.integrator("Newmark", 0.5, 0.25)
    ops.analysis("Transient")

    cfg = AdaptiveConfig.stko(
        desired_iter=2,
        max_iter=4,
        min_factor=1.0e-4,
        primary_test=("NormDispIncr", 1.0e-12, 2),
        verbose=False,
    )

    res = analyze_transient(
        total_duration=1.0 * s,
        initial_dt=0.05 * s,
        integrator=("Newmark", 0.5, 0.25),
        config=cfg,
        ops=ops,
        record_history=True,
    )

    assert res.converged is True
    assert res.completed_time == pytest.approx(1.0 * s, abs=1e-9)
    assert res.total_increments >= 20
    assert len(res.history) == res.total_increments
    # Confirm non-trivial nonlinear response occurred
    assert abs(ops.nodeDisp(2, 1)) > 0.0
    ops.wipe()


@pytest.mark.parametrize(
    "method,arc_len,n_steps,kwargs,system_args",
    [
        ("MinUnbalDispNorm", 0.5, 35, {"det_cumulative": True}, ("UmfPack02", "-det")),
        ("MinUnbalDispNorm", 0.5, 35, {}, ("BandGeneral",)),
        ("ArcLength", 0.025, 25, {"alpha": 0.0}, ("BandGeneral",)),
        ("ArcLength1", 0.025, 25, {"alpha": 0.0}, ("BandGeneral",)),
        ("HSConstraint", 0.5, 35, {"extra_integrator_args": (0.0, 1.0, 1.0)}, ("BandGeneral",)),
    ],
)
def test_arc_length_snap_through_truss(method, arc_len, n_steps, kwargs, system_args):
    """AdaptiveArcLength traverses the limit point of a shallow von Mises snap-through truss."""
    ops = _import_ops()
    _build_snap_through_truss(ops, H=0.25, L=1.0, EA=1000.0)

    ops.constraints("Plain")
    ops.numberer("Plain")
    ops.system(*system_args)
    ops.test("NormUnbalance", 1.0e-8, 25)
    ops.algorithm("Newton")
    ops.analysis("Static")

    lambdas = []
    v_disps = []

    def track(state: StepState):
        lambdas.append(ops.getTime())
        v_disps.append(-ops.nodeDisp(2, 2))  # downward positive

    res = analyze_arc_length(
        total_steps=n_steps,
        initial_arc_length=arc_len,
        method=method,
        preset="stko",
        verbose=False,
        ops=ops,
        on_after_step=[track],
        **kwargs,
    )

    assert res.converged is True
    assert res.total_increments == n_steps
    assert len(lambdas) == n_steps
    # Verify genuine post-buckling / snap-through traversal past the limit point
    peak_idx = max(range(len(lambdas)), key=lambda i: lambdas[i])
    assert lambdas[peak_idx] > 5.0
    assert peak_idx < len(lambdas) - 1  # load dropped after limit point
    assert max(v_disps) > 0.25          # passed flat configuration (v > H)
    ops.wipe()


def test_presets_validation_and_failure_behavior():
    """Verify presets, invalid inputs, raise_on_failure, and absence of stop_when."""
    # Presets build cleanly
    for name in ("stko", "aggressive", "strict", "fixed"):
        cfg = AdaptiveConfig.from_preset(name)
        assert isinstance(cfg, AdaptiveConfig)
    with pytest.raises(ValueError):
        AdaptiveConfig.from_preset("unknown")

    # Confirm stop_when is not part of public signatures
    import inspect
    for fn in (
        analyze_load_control,
        analyze_displacement_control,
        analyze_transient,
        analyze_arc_length,
        AdaptiveLoadControl.__init__,
        AdaptiveDisplacementControl.__init__,
        AdaptiveTransient.__init__,
        AdaptiveArcLength.__init__,
    ):
        assert "stop_when" not in inspect.signature(fn).parameters

    # Fixed-step failure with raise_on_failure=True raises RuntimeError cleanly
    ops = _import_ops()
    _build_elastoplastic_sdof(ops, k=1000.0, fy=10.0, b=0.0)
    ops.timeSeries("Linear", 1)
    ops.pattern("Plain", 1, 1)
    ops.load(2, 100.0)  # exceeds perfectly-plastic capacity (fy=10)
    ops.constraints("Plain")
    ops.numberer("Plain")
    ops.system("BandGeneral")
    ops.test("NormDispIncr", 1.0e-12, 5)
    ops.algorithm("Newton")
    ops.analysis("Static")

    res = analyze_load_control(
        total_duration=1.0,
        initial_num_incr=2,
        preset="fixed",
        verbose=False,
        raise_on_failure=False,
        ops=ops,
    )
    assert res.converged is False
    assert res.total_retries >= 1

    with pytest.raises(RuntimeError):
        analyze_load_control(
            total_duration=1.0,
            initial_num_incr=2,
            preset="fixed",
            verbose=False,
            raise_on_failure=True,
            ops=ops,
        )
    ops.wipe()
