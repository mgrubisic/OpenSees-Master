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


# ---------------------------------------------------------------------------
# HPC / MPI parallel_mode tests (Supek / Padobran / OpenSeesMP)
# ---------------------------------------------------------------------------

class _ThreadedMPIFabric:
    """In-process multi-rank MPI collective fabric (supports both comm.allreduce and ops.send/recv/Bcast)."""

    def __init__(self, nprocs: int):
        import queue
        import threading

        self.np = nprocs
        self._barrier = threading.Barrier(nprocs, timeout=5.0)
        self._lock = threading.Lock()
        self._allreduce_buf = {}
        self._p2p = {(src, dst): queue.Queue() for src in range(nprocs) for dst in range(nprocs) if src != dst}
        self._bcast_val = None
        self.comm_calls = 0
        self.ops_mpi_calls = 0

    def allreduce_max(self, pid: int, vals):
        with self._lock:
            self._allreduce_buf[pid] = list(vals)
            self.comm_calls += 1
        self._barrier.wait()
        out = [max(self._allreduce_buf[r][i] for r in range(self.np)) for i in range(len(vals))]
        self._barrier.wait()
        return out

    def send(self, src: int, dst: int, data):
        with self._lock:
            self.ops_mpi_calls += 1
        self._p2p[(src, dst)].put(list(data))

    def recv(self, dst: int, src: int):
        with self._lock:
            self.ops_mpi_calls += 1
        return self._p2p[(src, dst)].get(timeout=5.0)

    def bcast(self, pid: int, data=None):
        with self._lock:
            self.ops_mpi_calls += 1
            if pid == 0:
                self._bcast_val = list(data)
        self._barrier.wait()
        val = list(self._bcast_val)
        self._barrier.wait()
        return val


class _RankMockOps:
    """Per-rank mock OpenSeesPy object simulating a distributed or independent MPI rank."""

    def __init__(self, pid: int, nprocs: int, fabric: _ThreadedMPIFabric, *, fail_once_on=None, iters_by_call=None):
        self._pid = pid
        self._np = nprocs
        self._fabric = fabric
        self._fail_once_on = set(fail_once_on or ())
        self._iters_by_call = dict(iters_by_call or {})
        self.current_alg = "Newton"
        self.integrators_used = []
        self.call_count = 0
        self.dt_trace = []
        self._last_iter = 2

    def getPID(self):
        return self._pid

    def getNP(self):
        return self._np

    def algorithm(self, name, *args):
        self.current_alg = (name, args)

    def test(self, *args):
        pass

    def integrator(self, name, *args):
        self.integrators_used.append((name, args))

    def analyze(self, n, dt=None):
        self.call_count += 1
        self.dt_trace.append((self.call_count, dt, self.current_alg))
        key = (self.call_count, self.current_alg[0] if isinstance(self.current_alg, tuple) else self.current_alg)
        if key in self._fail_once_on:
            self._fail_once_on.remove(key)
            return -3
        self._last_iter = self._iters_by_call.get(self.call_count, 2)
        return 0

    def testIter(self):
        return self._last_iter

    def testNorms(self):
        return [1.0e-11]

    def send(self, flag, dst, *vals):
        assert flag == "-pid"
        self._fabric.send(self._pid, int(dst), vals)

    def recv(self, flag, src):
        assert flag == "-pid"
        return self._fabric.recv(self._pid, int(src))

    def Bcast(self, *vals):
        return self._fabric.bcast(self._pid, vals if self._pid == 0 else None)


def test_parallel_distributed_mpi_comm_sync_no_deadlock():
    """In distributed mode, asymmetric rank failures, iteration counts, and after-step hooks stay lock-stepped."""
    from concurrent.futures import ThreadPoolExecutor

    nprocs = 4
    fabric = _ThreadedMPIFabric(nprocs)

    class _MockComm:
        def __init__(self, pid):
            self._pid = pid

        def allreduce(self, vals, op=None):
            return fabric.allreduce_max(self._pid, vals)

    logs_by_rank = {r: [] for r in range(nprocs)}

    def run_rank(pid: int):
        # Only rank 2 fails on call 2 with Newton; only rank 1 sees 10 iterations on call 4
        fail_spec = {(2, "Newton")} if pid == 2 else set()
        iters_spec = {4: 10} if pid == 1 else {}
        mock_ops = _RankMockOps(pid, nprocs, fabric, fail_once_on=fail_spec, iters_by_call=iters_spec)

        triggered = {"done": False}

        def rank1_only_error_hook(state: StepState):
            # Only rank 1 requests step reduction on increment 3
            if pid == 1 and state.increment == 3 and not triggered["done"]:
                triggered["done"] = True
                return 1
            return 0

        cfg = AdaptiveConfig.stko(
            desired_iter=5,
            max_iter=25,
            parallel_mode="distributed",
            mpi_comm=_MockComm(pid),
            verbose=True,
            logger=logs_by_rank[pid].append,
        )
        res = analyze_transient(
            total_duration=0.4,
            initial_dt=0.1,
            config=cfg,
            ops=mock_ops,
            on_after_step=[rank1_only_error_hook],
            record_history=True,
        )
        return res, mock_ops

    with ThreadPoolExecutor(max_workers=nprocs) as ex:
        outputs = list(ex.map(run_rank, range(nprocs)))

    results = [o[0] for o in outputs]
    ops_list = [o[1] for o in outputs]

    # Every rank converged with bit-identical step history, factor sequence, and algorithms!
    ref = results[0]
    assert ref.converged is True
    assert ref.min_factor_seen < 1.0  # rank-1-only hook propagated to ALL ranks
    assert "ModifiedNewton" in ref.algorithm_counts  # rank-2-only Newton failure propagated to ALL ranks
    assert fabric.comm_calls > 0

    for pid, res in enumerate(results):
        assert res.converged is True
        assert res.total_increments == ref.total_increments
        assert res.total_retries == ref.total_retries
        assert res.min_factor_seen == pytest.approx(ref.min_factor_seen, rel=1e-15)
        assert res.algorithm_counts == ref.algorithm_counts
        assert [s.dt for s in res.history] == pytest.approx([s.dt for s in ref.history], rel=1e-15)
        assert [s.num_iter for s in res.history] == [s.num_iter for s in ref.history]
        assert ops_list[pid].dt_trace == ops_list[0].dt_trace

    # Only rank 0 emitted logs in distributed mode
    assert len(logs_by_rank[0]) > 0
    for pid in range(1, nprocs):
        assert len(logs_by_rank[pid]) == 0


def test_parallel_distributed_builtin_ops_send_recv_bcast_fallback():
    """Without mpi4py, distributed mode uses built-in ops.send/recv/Bcast and ParallelDisplacementControl."""
    from concurrent.futures import ThreadPoolExecutor

    nprocs = 3
    fabric = _ThreadedMPIFabric(nprocs)

    def run_rank(pid: int):
        # Asymmetric failure on rank 2 at call 1 forces fallback across all 3 ranks via ops.send/recv/Bcast
        fail_spec = {(1, "Newton")} if pid == 2 else set()
        mock_ops = _RankMockOps(pid, nprocs, fabric, fail_once_on=fail_spec)
        cfg = AdaptiveConfig.stko(parallel_mode="distributed", mpi_comm=None, verbose=False)
        solver = AdaptiveDisplacementControl(
            control_node=10,
            control_dof=1,
            target_disps=[0.0, 0.04],
            trial_disp_incr=0.01,
            ops=mock_ops,
            config=cfg,
            record_history=True,
        )
        # Ensure we specifically test the built-in ops.send/recv/Bcast backend even if mpi4py is installed
        solver._mpi_comm = None
        solver._mpi_max_op = None
        res = solver.run()
        return res, solver, mock_ops

    with ThreadPoolExecutor(max_workers=nprocs) as ex:
        outputs = list(ex.map(run_rank, range(nprocs)))

    assert fabric.ops_mpi_calls > 0
    ref_res = outputs[0][0]
    assert ref_res.converged is True
    assert "ModifiedNewton" in ref_res.algorithm_counts
    for res, solver, mock_ops in outputs:
        assert solver.integrator_name == "ParallelDisplacementControl"
        assert all(name == "ParallelDisplacementControl" for name, _ in mock_ops.integrators_used)
        assert res.total_increments == ref_res.total_increments
        assert res.algorithm_counts == ref_res.algorithm_counts


def test_parallel_independent_mode_and_arclength_guard():
    """Independent mode avoids MPI sync and uses serial DisplacementControl; ArcLength guards distributed mode."""
    fabric = _ThreadedMPIFabric(2)
    logs_rank1 = []
    mock_ops_rank1 = _RankMockOps(pid=1, nprocs=2, fabric=fabric)

    # 1. Independent DisplacementControl uses serial DisplacementControl, no MPI traffic, and [rank 1] logs
    cfg_ind = AdaptiveConfig.stko(
        parallel_mode="independent",
        verbose=True,
        logger=logs_rank1.append,
    )
    solver_dc = AdaptiveDisplacementControl(
        control_node=5,
        control_dof=1,
        target_disps=[0.0, 0.02],
        trial_disp_incr=0.01,
        ops=mock_ops_rank1,
        config=cfg_ind,
    )
    res_dc = solver_dc.run()
    assert res_dc.converged is True
    assert solver_dc.integrator_name == "DisplacementControl"
    assert fabric.ops_mpi_calls == 0
    assert fabric.comm_calls == 0
    assert any(line.startswith("[rank 1] ") for line in logs_rank1)

    # 2. AdaptiveArcLength blocks distributed/auto mode when np > 1, but succeeds in independent mode
    with pytest.raises(RuntimeError, match="distributed"):
        AdaptiveArcLength(10, 0.1, ops=mock_ops_rank1, preset="stko")

    res_arc = analyze_arc_length(
        total_steps=3,
        initial_arc_length=0.1,
        parallel_mode="independent",
        verbose=False,
        ops=mock_ops_rank1,
    )
    assert res_arc.converged is True
    assert fabric.ops_mpi_calls == 0

    # 3. Invalid parallel_mode raises ValueError; distributed mode on np==1 degrades cleanly to serial
    with pytest.raises(ValueError):
        AdaptiveConfig(parallel_mode="bogus")

    ops_serial = _RankMockOps(pid=0, nprocs=1, fabric=_ThreadedMPIFabric(1))
    s_deg = AdaptiveDisplacementControl(
        1, 1, [0.0, 0.01], 0.01, ops=ops_serial, config=AdaptiveConfig.stko(parallel_mode="distributed", verbose=False)
    )
    assert s_deg.effective_parallel_mode == "serial"
    assert s_deg.integrator_name == "DisplacementControl"

