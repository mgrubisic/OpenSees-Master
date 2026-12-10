"""
adaptive.py
===========
Pure-Python translation and generalization of ASDEA STKO's adaptive OpenSees
analysis templates:

- ``template_trans_rev.tcl``  -> :class:`AdaptiveTransient`
- ``template_dc_rev.tcl``     -> :class:`AdaptiveDisplacementControl`
- ``template_lc_rev.tcl``     -> :class:`AdaptiveLoadControl`

Features
--------
* Exact STKO step-size adaptation based on iteration count (``desired_iter``,
  ``max_iter``, ``min_factor``, ``max_factor``, ``max_factor_increment``,
  ``min_factor_increment``) with exact clamping onto target time / displacement.
* Optional non-adaptive fixed-step mode (``adaptive=False``).
* Optional multi-algorithm fallback chain (e.g. Newton -> ModifiedNewton ->
  NewtonLineSearch -> KrylovNewton -> BFGS -> ModifiedNewton -initial) and
  optional temporary test-tolerance relaxation before reducing the step size;
  primary algorithm & test are automatically restored after recovery.
* Full callback hook pipeline (``on_before_step``, ``on_after_step``) where
  ``on_after_step`` can return a non-zero status code (just like STKO's
  ``STKO_VAR_afterAnalyze_done``) to trigger step-size reduction from custom
  error controls (e.g. IMPL-EX error or energy balance drift).
* Automatic MPI / OpenSeesPy-MP awareness (``ops.getNP()``, ``ops.getPID()``):
  uses ``ParallelDisplacementControl`` when ``np > 1`` and logs only on rank 0.
"""

from __future__ import annotations

import math
from dataclasses import dataclass, field
from typing import Any, Callable, List, Optional, Sequence, Tuple


@dataclass(frozen=True)
class AlgorithmSpec:
    """One OpenSees solution algorithm configuration: ``ops.algorithm(name, *args)``."""

    name: str
    args: Tuple[Any, ...] = ()

    def apply(self, ops: Any) -> None:
        ops.algorithm(self.name, *self.args)

    def label(self) -> str:
        if not self.args:
            return self.name
        return f"{self.name}({', '.join(str(a) for a in self.args)})"


def default_algorithm_fallbacks() -> List[AlgorithmSpec]:
    """Conservative fallback chain tried on step failure before cutting dt/dU."""
    return [
        AlgorithmSpec("ModifiedNewton"),
        AlgorithmSpec("NewtonLineSearch", (0.8,)),
        AlgorithmSpec("KrylovNewton"),
        AlgorithmSpec("BFGS"),
        AlgorithmSpec("ModifiedNewton", ("-initial",)),
    ]


@dataclass
class AdaptiveConfig:
    """Parameters governing STKO-style adaptive stepping and convergence recovery."""

    # STKO adaptive factor parameters
    adaptive: bool = True
    max_factor: float = 1.0
    min_factor: float = 1.0e-4
    max_factor_increment: float = 1.5
    min_factor_increment: Optional[float] = None  # defaults to min_factor (STKO convention)
    desired_iter: int = 5
    max_iter: int = 25

    # Primary & fallback algorithms (optional; if primary_algorithm is None,
    # the caller's already-configured ops.algorithm() is left untouched unless
    # fallback_algorithms is non-empty, in which case primary_algorithm should be set)
    primary_algorithm: Optional[AlgorithmSpec] = None
    fallback_algorithms: Sequence[AlgorithmSpec] = field(default_factory=tuple)

    # Optional temporary test tolerance relaxation (used only as last resort
    # before cutting the step size, if primary_test is provided)
    primary_test: Optional[Tuple[Any, ...]] = None  # e.g. ("NormDispIncr", 1e-6, 25)
    relaxed_tol_factor: float = 1.0  # > 1.0 enables temporary relaxation (e.g. 10.0)

    # Safety & reporting
    max_total_steps: int = 5_000_000
    raise_on_failure: bool = False
    verbose: bool = True
    print_every: int = 1
    logger: Optional[Callable[[str], None]] = None

    def effective_min_factor_increment(self) -> float:
        return self.min_factor if self.min_factor_increment is None else self.min_factor_increment


@dataclass
class StepState:
    """Snapshot passed to ``on_before_step`` and ``on_after_step`` callbacks."""

    stage: int = 1
    cycle: int = 1
    increment: int = 1
    time: float = 0.0
    dt: float = 0.0
    initial_dt: float = 0.0
    total_duration: float = 0.0
    percentage: float = 0.0
    factor: float = 1.0
    num_iter: int = 0
    error_norm: float = 0.0
    status: int = 0
    du_increment: float = 0.0
    du_cumulative: float = 0.0
    algorithm_used: str = ""
    pid: int = 0
    np: int = 1


@dataclass
class AnalysisResult:
    """Final outcome summary returned by ``run()``."""

    converged: bool
    completed_time: float
    target_time: float
    total_increments: int
    total_retries: int
    max_iterations_seen: int
    min_factor_seen: float
    message: str = ""
    history: List[StepState] = field(default_factory=list)


# ---------------------------------------------------------------------------
# Internal helpers
# ---------------------------------------------------------------------------

def _get_mpi_info(ops: Any) -> Tuple[int, int]:
    try:
        np_ = int(ops.getNP())
        pid = int(ops.getPID())
        return pid, max(1, np_)
    except Exception:
        return 0, 1


def _read_test_stats(ops: Any) -> Tuple[int, float]:
    """Return ``(num_iter, last_norm)`` safely across serial & parallel OpenSeesPy."""
    num_iter = 0
    err_norm = 0.0
    try:
        num_iter = int(ops.testIter())
    except Exception:
        num_iter = 0
    try:
        norms = ops.testNorms()
        if norms and num_iter > 0:
            idx = min(num_iter - 1, len(norms) - 1)
            err_norm = float(norms[idx])
        elif norms:
            err_norm = float(norms[-1])
    except Exception:
        err_norm = 0.0
    return num_iter, err_norm


class _AdaptiveRunnerBase:
    """Shared convergence, fallback, hook, and logging machinery."""

    def __init__(
        self,
        ops: Any,
        config: Optional[AdaptiveConfig] = None,
        *,
        stage: int = 1,
        on_before_step: Optional[Sequence[Callable[[StepState], Any]]] = None,
        on_after_step: Optional[Sequence[Callable[[StepState], Any]]] = None,
        record_history: bool = False,
    ) -> None:
        self.ops = ops
        self.config = config or AdaptiveConfig()
        self.stage = int(stage)
        self.on_before_step: List[Callable[[StepState], Any]] = list(on_before_step or [])
        self.on_after_step: List[Callable[[StepState], Any]] = list(on_after_step or [])
        self.record_history = record_history
        self.pid, self.np = _get_mpi_info(ops)

    def add_hook(
        self,
        *,
        on_before: Optional[Callable[[StepState], Any]] = None,
        on_after: Optional[Callable[[StepState], Any]] = None,
    ) -> None:
        """Register additional callbacks (e.g. EnergyBalanceTracker, MonitorManager, EdpObserver)."""
        if on_before is not None:
            self.on_before_step.append(on_before)
        if on_after is not None:
            self.on_after_step.append(on_after)

    def _log(self, msg: str) -> None:
        if self.pid != 0 or not self.config.verbose:
            return
        if self.config.logger is not None:
            self.config.logger(msg)
        else:
            print(msg, flush=True)

    def _apply_primary_controls(self) -> None:
        if self.config.primary_algorithm is not None:
            self.config.primary_algorithm.apply(self.ops)
        if self.config.primary_test is not None:
            self.ops.test(*self.config.primary_test)

    def _attempt_step(self, analyze_fn: Callable[[], int]) -> Tuple[int, str]:
        """Try one step with primary algorithm, then optional fallbacks & relaxed tol."""
        cfg = self.config
        used_label = cfg.primary_algorithm.label() if cfg.primary_algorithm else "current"
        ok = int(analyze_fn())
        if ok == 0:
            return 0, used_label

        # Fallback algorithms at the same step size
        if cfg.fallback_algorithms:
            for alt in cfg.fallback_algorithms:
                try:
                    alt.apply(self.ops)
                except Exception:
                    continue
                ok = int(analyze_fn())
                if ok == 0:
                    used_label = alt.label()
                    self._apply_primary_controls()
                    return 0, used_label
            self._apply_primary_controls()

        # Optional relaxed test tolerance as last resort before cutting step
        if cfg.primary_test is not None and cfg.relaxed_tol_factor > 1.0 and len(cfg.primary_test) >= 2:
            relaxed = list(cfg.primary_test)
            try:
                relaxed[1] = float(relaxed[1]) * cfg.relaxed_tol_factor
                self.ops.test(*relaxed)
                ok = int(analyze_fn())
                if ok == 0:
                    used_label = f"{used_label}[tol*{cfg.relaxed_tol_factor:g}]"
                    self._apply_primary_controls()
                    return 0, used_label
            finally:
                self._apply_primary_controls()

        return ok, used_label

    def _run_before_hooks(self, state: StepState) -> None:
        for cb in self.on_before_step:
            cb(state)

    def _run_after_hooks(self, state: StepState) -> int:
        """Invoke all ``on_after_step`` callbacks; non-zero return signals custom error control."""
        after_err = 0
        for cb in self.on_after_step:
            res = cb(state)
            if isinstance(res, int) and res != 0:
                after_err = res
        return after_err

    def _adapt_factor_on_success(
        self,
        factor: float,
        num_iter: int,
        after_err: int,
    ) -> Tuple[float, bool]:
        """STKO factor update after a converged step. Returns ``(new_factor, custom_reduced)``."""
        cfg = self.config
        if not cfg.adaptive:
            return factor, False

        min_fi = cfg.effective_min_factor_increment()
        safe_iter = max(1, num_iter)

        if after_err != 0:
            # Mirror STKO's STKO_VAR_afterAnalyze_done != 0 branch
            factor_inc = max(min_fi, float(cfg.desired_iter) / float(max(1, cfg.max_iter)))
            new_factor = min(cfg.max_factor, factor * factor_inc)
            self._log(
                f"Reducing increment factor due to custom error controls. Factor = {new_factor:.6g}"
            )
            return new_factor, True

        factor_inc = min(cfg.max_factor_increment, float(cfg.desired_iter) / float(safe_iter))
        new_factor = min(cfg.max_factor, factor * factor_inc)
        if new_factor > factor:
            self._log(
                f"Increasing increment factor due to faster convergence. Factor = {new_factor:.6g}"
            )
        return new_factor, False

    def _adapt_factor_on_failure(self, factor: float) -> float:
        """STKO factor reduction after a failed step."""
        cfg = self.config
        min_fi = cfg.effective_min_factor_increment()
        factor_inc = max(min_fi, float(cfg.desired_iter) / float(max(1, cfg.max_iter)))
        new_factor = factor * factor_inc
        self._log(f"Reducing increment factor due to non-convergence. Factor = {new_factor:.6g}")
        return new_factor


# ---------------------------------------------------------------------------
# 1. Adaptive Transient Analysis (STKO template_trans_rev.tcl)
# ---------------------------------------------------------------------------

class AdaptiveTransient(_AdaptiveRunnerBase):
    """Adaptive (or fixed-step) transient analysis loop mirroring STKO ``template_trans_rev.tcl``.

    Parameters
    ----------
    ops : module
        ``openseespy.opensees`` module.
    total_duration : float
        Duration to advance (relative to start of this stage).
    initial_dt : float, optional
        Initial time increment. Provide either ``initial_dt`` or ``initial_num_incr``.
    initial_num_incr : int, optional
        Number of initial increments (``initial_dt = total_duration / initial_num_incr``).
    integrator_spec : tuple, optional
        Optional integrator args re-applied before each step, e.g.
        ``("Newmark", 0.5, 0.25)`` or ``("HHT", 0.9)``. If omitted, the
        caller's already-configured transient integrator is kept.
    """

    def __init__(
        self,
        ops: Any,
        total_duration: float,
        *,
        initial_dt: Optional[float] = None,
        initial_num_incr: Optional[int] = None,
        integrator_spec: Optional[Tuple[Any, ...]] = None,
        config: Optional[AdaptiveConfig] = None,
        stage: int = 1,
        on_before_step: Optional[Sequence[Callable[[StepState], Any]]] = None,
        on_after_step: Optional[Sequence[Callable[[StepState], Any]]] = None,
        record_history: bool = False,
    ) -> None:
        super().__init__(
            ops,
            config=config,
            stage=stage,
            on_before_step=on_before_step,
            on_after_step=on_after_step,
            record_history=record_history,
        )
        if total_duration <= 0.0:
            raise ValueError("total_duration must be > 0")
        if initial_dt is None and initial_num_incr is None:
            raise ValueError("Provide either initial_dt or initial_num_incr")
        if initial_dt is not None:
            if initial_dt <= 0.0:
                raise ValueError("initial_dt must be > 0")
            self.initial_dt = float(initial_dt)
        else:
            if initial_num_incr <= 0:
                raise ValueError("initial_num_incr must be > 0")
            self.initial_dt = float(total_duration) / float(initial_num_incr)

        self.total_duration = float(total_duration)
        self.integrator_spec = integrator_spec

    def run(self) -> AnalysisResult:
        cfg = self.config
        self._apply_primary_controls()

        time_tol = abs(self.initial_dt) * 1.0e-8
        elapsed = 0.0
        factor = 1.0
        increment = 1
        retries = 0
        max_iter_seen = 0
        min_factor_seen = 1.0
        history: List[StepState] = []

        while increment <= cfg.max_total_steps:
            if elapsed >= self.total_duration - time_tol:
                self._log(f"Target time has been reached. Current time = {elapsed:.6g}\nSUCCESS.")
                return AnalysisResult(
                    converged=True,
                    completed_time=elapsed,
                    target_time=self.total_duration,
                    total_increments=increment - 1,
                    total_retries=retries,
                    max_iterations_seen=max_iter_seen,
                    min_factor_seen=min_factor_seen,
                    message="SUCCESS",
                    history=history,
                )

            dt = self.initial_dt * factor
            if elapsed + dt > self.total_duration - time_tol:
                dt = self.total_duration - elapsed

            if self.integrator_spec is not None:
                self.ops.integrator(*self.integrator_spec)

            state = StepState(
                stage=self.stage,
                cycle=1,
                increment=increment,
                time=elapsed,
                dt=dt,
                initial_dt=self.initial_dt,
                total_duration=self.total_duration,
                percentage=elapsed / self.total_duration,
                factor=factor,
                pid=self.pid,
                np=self.np,
            )
            self._run_before_hooks(state)

            ok, alg_used = self._attempt_step(lambda: self.ops.analyze(1, dt))
            state.status = ok
            state.algorithm_used = alg_used

            if ok == 0:
                num_iter, err_norm = _read_test_stats(self.ops)
                elapsed += dt
                state.time = elapsed
                state.num_iter = num_iter
                state.error_norm = err_norm
                state.percentage = min(1.0, elapsed / self.total_duration)
                max_iter_seen = max(max_iter_seen, num_iter)

                after_err = self._run_after_hooks(state)

                if increment % max(1, cfg.print_every) == 0 or elapsed >= self.total_duration - time_tol:
                    self._log(
                        f"Increment: {increment:6d} | dT: {dt:10.4e} | Iterations: {num_iter:4d} "
                        f"| Norm: {err_norm:8.3e} | Progress: {state.percentage * 100.0:7.3f} %"
                    )
                if self.record_history:
                    history.append(state)

                factor, _ = self._adapt_factor_on_success(factor, num_iter, after_err)
                min_factor_seen = min(min_factor_seen, factor)
                increment += 1
            else:
                retries += 1
                if not cfg.adaptive:
                    msg = f"ERROR: fixed-step transient analysis failed at t={elapsed:.6g}, dt={dt:.6g}"
                    self._log(msg)
                    if cfg.raise_on_failure:
                        raise RuntimeError(msg)
                    return AnalysisResult(
                        converged=False,
                        completed_time=elapsed,
                        target_time=self.total_duration,
                        total_increments=increment - 1,
                        total_retries=retries,
                        max_iterations_seen=max_iter_seen,
                        min_factor_seen=min_factor_seen,
                        message=msg,
                        history=history,
                    )
                factor = self._adapt_factor_on_failure(factor)
                min_factor_seen = min(min_factor_seen, factor)
                if factor < cfg.min_factor:
                    msg = (
                        f"ERROR: current factor is less than minimum allowed "
                        f"({factor:.6g} < {cfg.min_factor:.6g}) at t={elapsed:.6g}"
                    )
                    self._log(msg)
                    if cfg.raise_on_failure:
                        raise RuntimeError(msg)
                    return AnalysisResult(
                        converged=False,
                        completed_time=elapsed,
                        target_time=self.total_duration,
                        total_increments=increment - 1,
                        total_retries=retries,
                        max_iterations_seen=max_iter_seen,
                        min_factor_seen=min_factor_seen,
                        message=msg,
                        history=history,
                    )

        msg = f"ERROR: exceeded max_total_steps ({cfg.max_total_steps})"
        if cfg.raise_on_failure:
            raise RuntimeError(msg)
        return AnalysisResult(
            converged=False,
            completed_time=elapsed,
            target_time=self.total_duration,
            total_increments=increment - 1,
            total_retries=retries,
            max_iterations_seen=max_iter_seen,
            min_factor_seen=min_factor_seen,
            message=msg,
            history=history,
        )


# ---------------------------------------------------------------------------
# 2. Adaptive Cyclic Displacement Control (STKO template_dc_rev.tcl)
# ---------------------------------------------------------------------------

class AdaptiveDisplacementControl(_AdaptiveRunnerBase):
    """Adaptive monotonic or cyclic displacement-control loop mirroring STKO ``template_dc_rev.tcl``.

    Automatically chooses ``ParallelDisplacementControl`` when ``ops.getNP() > 1``
    (unless overridden via ``integrator_name``) and ``DisplacementControl`` in serial.

    Parameters
    ----------
    ops : module
        ``openseespy.opensees`` module.
    control_node : int
        Tag of control node.
    control_dof : int
        1-based DOF index at ``control_node``.
    target_disps : sequence of float
        Target absolute displacements per waypoint, starting with the initial
        displacement (e.g. ``[0.0, 0.05]`` for monotonic pushover, or
        ``[0.0, 0.01, -0.01, 0.02, -0.02, 0.0]`` for cyclic loading).
    trial_disp_incr : float
        Positive nominal displacement increment size.
    pseudo_times : sequence of float, optional
        Monotonic pseudo-time coordinates matching ``target_disps``. If omitted,
        cumulative path length is used so progress spans ``0..100%``.
    """

    def __init__(
        self,
        ops: Any,
        control_node: int,
        control_dof: int,
        target_disps: Sequence[float],
        trial_disp_incr: float,
        *,
        pseudo_times: Optional[Sequence[float]] = None,
        integrator_name: Optional[str] = None,
        config: Optional[AdaptiveConfig] = None,
        stage: int = 1,
        on_before_step: Optional[Sequence[Callable[[StepState], Any]]] = None,
        on_after_step: Optional[Sequence[Callable[[StepState], Any]]] = None,
        record_history: bool = False,
    ) -> None:
        super().__init__(
            ops,
            config=config,
            stage=stage,
            on_before_step=on_before_step,
            on_after_step=on_after_step,
            record_history=record_history,
        )
        if len(target_disps) < 2:
            raise ValueError("target_disps must contain at least 2 points (start and target)")
        if trial_disp_incr <= 0.0:
            raise ValueError("trial_disp_incr must be > 0")

        self.control_node = int(control_node)
        self.control_dof = int(control_dof)
        self.target_disps = [float(u) for u in target_disps]
        self.trial_disp_incr = float(trial_disp_incr)

        if pseudo_times is None:
            t = [0.0]
            for i in range(1, len(self.target_disps)):
                t.append(t[-1] + abs(self.target_disps[i] - self.target_disps[i - 1]))
            self.pseudo_times = t
        else:
            if len(pseudo_times) != len(self.target_disps):
                raise ValueError("pseudo_times must have the same length as target_disps")
            self.pseudo_times = [float(x) for x in pseudo_times]

        if integrator_name is not None:
            self.integrator_name = integrator_name
        else:
            self.integrator_name = (
                "ParallelDisplacementControl" if self.np > 1 else "DisplacementControl"
            )

    def run(self) -> AnalysisResult:
        cfg = self.config
        self._apply_primary_controls()

        ncycles = len(self.target_disps) - 1
        total_duration = self.pseudo_times[-1] - self.pseudo_times[0]
        if total_duration <= 0.0:
            total_duration = 1.0

        self._log(f"TOTAL DURATION (pseudo-time): {total_duration:.6g} ({ncycles} cycle segment(s))")

        increment = 1
        retries = 0
        max_iter_seen = 0
        min_factor_seen = 1.0
        history: List[StepState] = []
        current_time = self.pseudo_times[0]

        for cycle_idx in range(1, ncycles + 1):
            t_old = self.pseudo_times[cycle_idx - 1]
            t_new = self.pseudo_times[cycle_idx]
            u_old = self.target_disps[cycle_idx - 1]
            u_new = self.target_disps[cycle_idx]

            DT = t_new - t_old
            DU = u_new - u_old
            if abs(DU) <= 1.0e-15:
                continue

            nsteps = max(1, int(math.ceil(abs(DU) / abs(self.trial_disp_incr))))
            dU = DU / float(nsteps)
            dU_tol = abs(dU) * 1.0e-8
            dT = DT / float(nsteps)

            self._log("=" * 70)
            self._log(f"CYCLE {cycle_idx}/{ncycles} : nsteps = {nsteps}; dU = {dU:.6g}; dT = {dT:.6g}")
            self._log("=" * 70)

            factor = 1.0
            du_cum = 0.0
            current_time = t_old

            while increment <= cfg.max_total_steps:
                if abs(du_cum - DU) <= 1.0e-10:
                    self._log(
                        f"Target displacement reached for cycle {cycle_idx}. DU = {du_cum:.6g}\nSUCCESS."
                    )
                    break

                du_adapt = dU * factor
                if abs(du_cum + du_adapt) > abs(DU) - dU_tol:
                    du_adapt = DU - du_cum

                dt_step = dT * (du_adapt / dU) if abs(dU) > 0.0 else 0.0
                self.ops.integrator(
                    self.integrator_name, self.control_node, self.control_dof, du_adapt
                )

                state = StepState(
                    stage=self.stage,
                    cycle=cycle_idx,
                    increment=increment,
                    time=current_time,
                    dt=dt_step,
                    initial_dt=dT,
                    total_duration=total_duration,
                    percentage=(current_time - self.pseudo_times[0]) / total_duration,
                    factor=factor,
                    du_increment=du_adapt,
                    du_cumulative=du_cum,
                    pid=self.pid,
                    np=self.np,
                )
                self._run_before_hooks(state)

                ok, alg_used = self._attempt_step(lambda: self.ops.analyze(1))
                state.status = ok
                state.algorithm_used = alg_used

                if ok == 0:
                    num_iter, err_norm = _read_test_stats(self.ops)
                    du_cum += du_adapt
                    current_time += dt_step
                    state.time = current_time
                    state.du_cumulative = du_cum
                    state.num_iter = num_iter
                    state.error_norm = err_norm
                    state.percentage = min(
                        1.0, (current_time - self.pseudo_times[0]) / total_duration
                    )
                    max_iter_seen = max(max_iter_seen, num_iter)

                    after_err = self._run_after_hooks(state)

                    if increment % max(1, cfg.print_every) == 0 or abs(du_cum - DU) <= 1.0e-10:
                        self._log(
                            f"Increment: {increment:6d} | dU: {du_adapt:10.4e} | Iterations: {num_iter:4d} "
                            f"| Norm: {err_norm:8.3e} | Progress: {state.percentage * 100.0:7.3f} %"
                        )
                    if self.record_history:
                        history.append(state)

                    factor, _ = self._adapt_factor_on_success(factor, num_iter, after_err)
                    min_factor_seen = min(min_factor_seen, factor)
                    increment += 1
                else:
                    retries += 1
                    if not cfg.adaptive:
                        msg = (
                            f"ERROR: fixed-step DisplacementControl failed at cycle {cycle_idx}, "
                            f"dU_cum={du_cum:.6g}"
                        )
                        self._log(msg)
                        if cfg.raise_on_failure:
                            raise RuntimeError(msg)
                        return AnalysisResult(
                            converged=False,
                            completed_time=current_time,
                            target_time=self.pseudo_times[-1],
                            total_increments=increment - 1,
                            total_retries=retries,
                            max_iterations_seen=max_iter_seen,
                            min_factor_seen=min_factor_seen,
                            message=msg,
                            history=history,
                        )
                    factor = self._adapt_factor_on_failure(factor)
                    min_factor_seen = min(min_factor_seen, factor)
                    if factor < cfg.min_factor:
                        msg = (
                            f"ERROR: current factor is less than minimum allowed "
                            f"({factor:.6g} < {cfg.min_factor:.6g}) at cycle {cycle_idx}, "
                            f"dU_cum={du_cum:.6g}"
                        )
                        self._log(msg)
                        if cfg.raise_on_failure:
                            raise RuntimeError(msg)
                        return AnalysisResult(
                            converged=False,
                            completed_time=current_time,
                            target_time=self.pseudo_times[-1],
                            total_increments=increment - 1,
                            total_retries=retries,
                            max_iterations_seen=max_iter_seen,
                            min_factor_seen=min_factor_seen,
                            message=msg,
                            history=history,
                        )

        return AnalysisResult(
            converged=True,
            completed_time=current_time,
            target_time=self.pseudo_times[-1],
            total_increments=increment - 1,
            total_retries=retries,
            max_iterations_seen=max_iter_seen,
            min_factor_seen=min_factor_seen,
            message="SUCCESS",
            history=history,
        )


# ---------------------------------------------------------------------------
# 3. Adaptive Load Control Analysis (STKO template_lc_rev.tcl)
# ---------------------------------------------------------------------------

class AdaptiveLoadControl(_AdaptiveRunnerBase):
    """Adaptive static load-control loop mirroring STKO ``template_lc_rev.tcl``.

    Parameters
    ----------
    ops : module
        ``openseespy.opensees`` module.
    total_duration : float
        Total load factor / pseudo-time duration (typically ``1.0``).
    initial_num_incr : int
        Initial number of increments (``dlambda_0 = total_duration / initial_num_incr``).
    integrator_name : str
        Static integrator name (default ``"LoadControl"``).
    extra_integrator_args : tuple, optional
        Extra arguments appended after ``dlambda`` to ``ops.integrator(...)``.
    """

    def __init__(
        self,
        ops: Any,
        total_duration: float = 1.0,
        *,
        initial_num_incr: int = 10,
        integrator_name: str = "LoadControl",
        extra_integrator_args: Tuple[Any, ...] = (),
        config: Optional[AdaptiveConfig] = None,
        stage: int = 1,
        on_before_step: Optional[Sequence[Callable[[StepState], Any]]] = None,
        on_after_step: Optional[Sequence[Callable[[StepState], Any]]] = None,
        record_history: bool = False,
    ) -> None:
        super().__init__(
            ops,
            config=config,
            stage=stage,
            on_before_step=on_before_step,
            on_after_step=on_after_step,
            record_history=record_history,
        )
        if total_duration <= 0.0:
            raise ValueError("total_duration must be > 0")
        if initial_num_incr <= 0:
            raise ValueError("initial_num_incr must be > 0")
        self.total_duration = float(total_duration)
        self.initial_dt = float(total_duration) / float(initial_num_incr)
        self.integrator_name = integrator_name
        self.extra_integrator_args = extra_integrator_args

    def run(self) -> AnalysisResult:
        cfg = self.config
        self._apply_primary_controls()

        time_tol = abs(self.initial_dt) * 1.0e-8
        elapsed = 0.0
        factor = 1.0
        increment = 1
        retries = 0
        max_iter_seen = 0
        min_factor_seen = 1.0
        history: List[StepState] = []

        while increment <= cfg.max_total_steps:
            if elapsed >= self.total_duration - time_tol:
                self._log(f"Target load factor reached. Current = {elapsed:.6g}\nSUCCESS.")
                return AnalysisResult(
                    converged=True,
                    completed_time=elapsed,
                    target_time=self.total_duration,
                    total_increments=increment - 1,
                    total_retries=retries,
                    max_iterations_seen=max_iter_seen,
                    min_factor_seen=min_factor_seen,
                    message="SUCCESS",
                    history=history,
                )

            dlam = self.initial_dt * factor
            if elapsed + dlam > self.total_duration - time_tol:
                dlam = self.total_duration - elapsed

            self.ops.integrator(self.integrator_name, dlam, *self.extra_integrator_args)

            state = StepState(
                stage=self.stage,
                cycle=1,
                increment=increment,
                time=elapsed,
                dt=dlam,
                initial_dt=self.initial_dt,
                total_duration=self.total_duration,
                percentage=elapsed / self.total_duration,
                factor=factor,
                pid=self.pid,
                np=self.np,
            )
            self._run_before_hooks(state)

            ok, alg_used = self._attempt_step(lambda: self.ops.analyze(1))
            state.status = ok
            state.algorithm_used = alg_used

            if ok == 0:
                num_iter, err_norm = _read_test_stats(self.ops)
                elapsed += dlam
                state.time = elapsed
                state.num_iter = num_iter
                state.error_norm = err_norm
                state.percentage = min(1.0, elapsed / self.total_duration)
                max_iter_seen = max(max_iter_seen, num_iter)

                after_err = self._run_after_hooks(state)

                if increment % max(1, cfg.print_every) == 0 or elapsed >= self.total_duration - time_tol:
                    self._log(
                        f"Increment: {increment:6d} | dLam: {dlam:10.4e} | Iterations: {num_iter:4d} "
                        f"| Norm: {err_norm:8.3e} | Progress: {state.percentage * 100.0:7.3f} %"
                    )
                if self.record_history:
                    history.append(state)

                factor, _ = self._adapt_factor_on_success(factor, num_iter, after_err)
                min_factor_seen = min(min_factor_seen, factor)
                increment += 1
            else:
                retries += 1
                if not cfg.adaptive:
                    msg = f"ERROR: fixed-step LoadControl failed at lam={elapsed:.6g}"
                    self._log(msg)
                    if cfg.raise_on_failure:
                        raise RuntimeError(msg)
                    return AnalysisResult(
                        converged=False,
                        completed_time=elapsed,
                        target_time=self.total_duration,
                        total_increments=increment - 1,
                        total_retries=retries,
                        max_iterations_seen=max_iter_seen,
                        min_factor_seen=min_factor_seen,
                        message=msg,
                        history=history,
                    )
                factor = self._adapt_factor_on_failure(factor)
                min_factor_seen = min(min_factor_seen, factor)
                if factor < cfg.min_factor:
                    msg = (
                        f"ERROR: current factor is less than minimum allowed "
                        f"({factor:.6g} < {cfg.min_factor:.6g}) at lam={elapsed:.6g}"
                    )
                    self._log(msg)
                    if cfg.raise_on_failure:
                        raise RuntimeError(msg)
                    return AnalysisResult(
                        converged=False,
                        completed_time=elapsed,
                        target_time=self.total_duration,
                        total_increments=increment - 1,
                        total_retries=retries,
                        max_iterations_seen=max_iter_seen,
                        min_factor_seen=min_factor_seen,
                        message=msg,
                        history=history,
                    )

        msg = f"ERROR: exceeded max_total_steps ({cfg.max_total_steps})"
        if cfg.raise_on_failure:
            raise RuntimeError(msg)
        return AnalysisResult(
            converged=False,
            completed_time=elapsed,
            target_time=self.total_duration,
            total_increments=increment - 1,
            total_retries=retries,
            max_iterations_seen=max_iter_seen,
            min_factor_seen=min_factor_seen,
            message=msg,
            history=history,
        )
