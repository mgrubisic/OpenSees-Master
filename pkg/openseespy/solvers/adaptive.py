"""STKO-style adaptive static and transient analysis solvers for OpenSeesPy.

Provides four adaptive analysis drivers with automatic step-size adaptation,
multi-algorithm fallback recovery, optional temporary test-tolerance
relaxation, callback hooks, and MPI / OpenSeesPy-MP awareness:

1. :class:`AdaptiveLoadControl` / :func:`analyze_load_control`
   Static load-control analysis (gravity, monotonic load ramping).
2. :class:`AdaptiveDisplacementControl` / :func:`analyze_displacement_control`
   Monotonic pushover and cyclic quasi-static displacement-control analysis
   (automatically switches to ``ParallelDisplacementControl`` when ``np > 1``).
3. :class:`AdaptiveTransient` / :func:`analyze_transient`
   Nonlinear dynamic time-history analysis (Newmark, HHT, GeneralizedAlpha,
   GS4, TRBDF2, ExplicitBathe, etc.).
4. :class:`AdaptiveArcLength` / :func:`analyze_arc_length`
   Static path-following analysis for snap-through and snap-back problems
   (``MinUnbalDispNorm`` including ``-det`` / ``-detCumulative``,
   ``ArcLength``, ``ArcLength1``, and ``HSConstraint``).
"""
from __future__ import annotations

import math
from dataclasses import dataclass, field
from typing import Any, Callable, Dict, List, Optional, Sequence, Tuple, Union


def _resolve_ops(ops: Any = None) -> Any:
    """Return the active OpenSeesPy module (``openseespy.opensees`` or raw ``opensees``)."""
    if ops is not None:
        return ops
    try:
        import openseespy.opensees as _ops
        return _ops
    except ImportError:
        import opensees as _ops  # raw CMake build (opensees.pyd / opensees.so)
        return _ops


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


def _coerce_algorithm(
    alg: Optional[Union[str, AlgorithmSpec, Sequence[Any]]],
) -> Optional[AlgorithmSpec]:
    if alg is None:
        return None
    if isinstance(alg, AlgorithmSpec):
        return alg
    if isinstance(alg, str):
        return AlgorithmSpec(alg)
    seq = tuple(alg)
    if not seq:
        raise ValueError("Algorithm specification tuple/list cannot be empty.")
    return AlgorithmSpec(str(seq[0]), seq[1:])


def default_algorithm_fallbacks() -> List[AlgorithmSpec]:
    """Conservative STKO-style fallback chain tried on step failure before cutting step size."""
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

    # Primary & fallback algorithms
    primary_algorithm: Optional[AlgorithmSpec] = None
    fallback_algorithms: Sequence[AlgorithmSpec] = field(default_factory=tuple)

    # Optional temporary test tolerance relaxation (last resort before cutting step)
    primary_test: Optional[Tuple[Any, ...]] = None  # e.g. ("NormDispIncr", 1e-6, 25)
    relaxed_tol_factor: float = 1.0  # > 1.0 enables temporary relaxation (e.g. 10.0)

    # Safety & reporting
    max_total_steps: int = 5_000_000
    raise_on_failure: bool = False
    verbose: bool = True
    print_every: int = 1
    logger: Optional[Callable[[str], None]] = None

    # HPC / MPI parallel execution control (Supek / Padobran / OpenSeesMP)
    # - "auto"        : "distributed" when ops.getNP() > 1, else "serial"
    # - "distributed" : 1 partitioned model across MPI ranks (lock-step MPI sync + ParallelDisplacementControl)
    # - "independent" : N independent models/records across ranks (no MPI sync, serial DisplacementControl)
    # - "serial"      : force single-rank behavior without MPI calls
    parallel_mode: str = "auto"
    mpi_comm: Any = None  # optional mpi4py communicator (e.g. MPI.COMM_WORLD or split subcomm)

    def __post_init__(self) -> None:
        valid_modes = ("auto", "serial", "distributed", "independent")
        if self.parallel_mode not in valid_modes:
            raise ValueError(
                f"Unknown parallel_mode {self.parallel_mode!r}. Expected one of: {', '.join(valid_modes)}."
            )

    def effective_min_factor_increment(self) -> float:
        return self.min_factor if self.min_factor_increment is None else self.min_factor_increment

    @classmethod
    def stko(
        cls,
        *,
        algorithm: Optional[Union[str, AlgorithmSpec, Sequence[Any]]] = "Newton",
        test: Optional[Tuple[Any, ...]] = None,
        **overrides: Any,
    ) -> "AdaptiveConfig":
        """Recommended STKO-style preset: adaptive stepping + multi-algorithm fallback chain."""
        params: Dict[str, Any] = dict(
            adaptive=True,
            max_factor=1.0,
            min_factor=1.0e-4,
            max_factor_increment=1.5,
            desired_iter=5,
            max_iter=25,
            primary_algorithm=_coerce_algorithm(algorithm),
            fallback_algorithms=default_algorithm_fallbacks(),
            primary_test=tuple(test) if test is not None else None,
            relaxed_tol_factor=1.0,
        )
        params.update(overrides)
        return cls(**params)

    @classmethod
    def aggressive(
        cls,
        *,
        algorithm: Optional[Union[str, AlgorithmSpec, Sequence[Any]]] = "Newton",
        test: Optional[Tuple[Any, ...]] = None,
        relaxed_tol_factor: float = 10.0,
        **overrides: Any,
    ) -> "AdaptiveConfig":
        """STKO preset plus temporary tolerance relaxation (requires ``test``) before cutting step."""
        params: Dict[str, Any] = dict(
            adaptive=True,
            max_factor=1.0,
            min_factor=1.0e-5,
            max_factor_increment=1.5,
            desired_iter=6,
            max_iter=30,
            primary_algorithm=_coerce_algorithm(algorithm),
            fallback_algorithms=default_algorithm_fallbacks(),
            primary_test=tuple(test) if test is not None else None,
            relaxed_tol_factor=float(relaxed_tol_factor),
        )
        params.update(overrides)
        return cls(**params)

    @classmethod
    def strict(
        cls,
        *,
        algorithm: Optional[Union[str, AlgorithmSpec, Sequence[Any]]] = None,
        test: Optional[Tuple[Any, ...]] = None,
        **overrides: Any,
    ) -> "AdaptiveConfig":
        """Adaptive step-size control only, keeping the primary algorithm and strict tolerance."""
        params: Dict[str, Any] = dict(
            adaptive=True,
            max_factor=1.0,
            min_factor=1.0e-4,
            max_factor_increment=1.5,
            desired_iter=5,
            max_iter=25,
            primary_algorithm=_coerce_algorithm(algorithm),
            fallback_algorithms=(),
            primary_test=tuple(test) if test is not None else None,
            relaxed_tol_factor=1.0,
        )
        params.update(overrides)
        return cls(**params)

    @classmethod
    def fixed(
        cls,
        *,
        algorithm: Optional[Union[str, AlgorithmSpec, Sequence[Any]]] = None,
        test: Optional[Tuple[Any, ...]] = None,
        **overrides: Any,
    ) -> "AdaptiveConfig":
        """Non-adaptive fixed-step driver with structured logging and ``AnalysisResult`` output."""
        params: Dict[str, Any] = dict(
            adaptive=False,
            primary_algorithm=_coerce_algorithm(algorithm),
            fallback_algorithms=(),
            primary_test=tuple(test) if test is not None else None,
            relaxed_tol_factor=1.0,
        )
        params.update(overrides)
        return cls(**params)

    @classmethod
    def from_preset(
        cls,
        preset: str = "stko",
        *,
        algorithm: Optional[Union[str, AlgorithmSpec, Sequence[Any]]] = None,
        test: Optional[Tuple[Any, ...]] = None,
        **overrides: Any,
    ) -> "AdaptiveConfig":
        """Construct an :class:`AdaptiveConfig` from a named preset."""
        key = preset.strip().lower()
        if key == "stko":
            return cls.stko(
                algorithm="Newton" if algorithm is None else algorithm,
                test=test,
                **overrides,
            )
        if key == "aggressive":
            return cls.aggressive(
                algorithm="Newton" if algorithm is None else algorithm,
                test=test,
                **overrides,
            )
        if key == "strict":
            return cls.strict(algorithm=algorithm, test=test, **overrides)
        if key == "fixed":
            return cls.fixed(algorithm=algorithm, test=test, **overrides)
        raise ValueError(
            f"Unknown preset {preset!r}. Expected one of: 'stko', 'aggressive', 'strict', 'fixed'."
        )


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
    """Final outcome summary returned by every solver's ``run()`` method."""

    converged: bool
    completed_time: float
    target_time: float
    total_increments: int
    total_retries: int
    max_iterations_seen: int
    min_factor_seen: float
    message: str = ""
    algorithm_counts: Dict[str, int] = field(default_factory=dict)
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


def _resolve_config(
    config: Optional[AdaptiveConfig],
    preset: Optional[str],
    *,
    algorithm: Optional[Union[str, AlgorithmSpec, Sequence[Any]]] = None,
    test: Optional[Tuple[Any, ...]] = None,
    verbose: Optional[bool] = None,
    raise_on_failure: Optional[bool] = None,
    print_every: Optional[int] = None,
    parallel_mode: Optional[str] = None,
    mpi_comm: Any = None,
) -> AdaptiveConfig:
    if config is not None:
        return config
    overrides: Dict[str, Any] = {}
    if verbose is not None:
        overrides["verbose"] = verbose
    if raise_on_failure is not None:
        overrides["raise_on_failure"] = raise_on_failure
    if print_every is not None:
        overrides["print_every"] = print_every
    if parallel_mode is not None:
        overrides["parallel_mode"] = parallel_mode
    if mpi_comm is not None:
        overrides["mpi_comm"] = mpi_comm
    return AdaptiveConfig.from_preset(
        preset or "stko",
        algorithm=algorithm,
        test=test,
        **overrides,
    )


def _as_float_list(val: Any) -> List[float]:
    if isinstance(val, (list, tuple)):
        return [float(x) for x in val]
    return [float(val)]


class _AdaptiveRunnerBase:
    """Shared convergence, fallback, MPI synchronization, hook, and logging machinery."""

    def __init__(
        self,
        *,
        ops: Any = None,
        config: Optional[AdaptiveConfig] = None,
        preset: Optional[str] = None,
        stage: int = 1,
        on_before_step: Optional[Sequence[Callable[[StepState], Any]]] = None,
        on_after_step: Optional[Sequence[Callable[[StepState], Any]]] = None,
        record_history: bool = False,
    ) -> None:
        self.ops = _resolve_ops(ops)
        if config is not None:
            self.config = config
        elif preset is not None:
            self.config = AdaptiveConfig.from_preset(preset)
        else:
            self.config = AdaptiveConfig.stko()
        self.stage = int(stage)
        self.on_before_step: List[Callable[[StepState], Any]] = list(on_before_step or [])
        self.on_after_step: List[Callable[[StepState], Any]] = list(on_after_step or [])
        self.record_history = record_history
        self.pid, self.np = _get_mpi_info(self.ops)
        self.effective_parallel_mode = self._resolve_parallel_mode()
        self._mpi_comm, self._mpi_max_op = self._resolve_mpi_backend()

    def _resolve_parallel_mode(self) -> str:
        mode = self.config.parallel_mode
        if mode == "serial":
            return "serial"
        if mode == "independent":
            return "independent"
        if mode in ("auto", "distributed"):
            return "distributed" if self.np > 1 else "serial"
        raise ValueError(f"Unknown parallel_mode {mode!r}")

    def _resolve_mpi_backend(self) -> Tuple[Any, Any]:
        """Resolve optional mpi4py communicator when running in distributed MPI mode."""
        if self.effective_parallel_mode != "distributed" or self.np <= 1:
            return None, None
        if self.config.mpi_comm is not None:
            try:
                from mpi4py import MPI
                return self.config.mpi_comm, MPI.MAX
            except Exception:
                return self.config.mpi_comm, None
        try:
            from mpi4py import MPI
            if MPI.Is_initialized():
                comm = MPI.COMM_WORLD
                if comm.Get_size() == self.np:
                    return comm, MPI.MAX
        except Exception:
            pass
        return None, None

    def _mpi_allreduce_max(self, values: Tuple[int, ...]) -> Tuple[int, ...]:
        """Collective element-wise MAX across all ranks in distributed MPI mode.

        Uses ``mpi4py`` when available (lowest overhead on Cray Slingshot / OpenMPI),
        falling back cleanly to OpenSeesPy's built-in ``send`` / ``recv`` / ``Bcast``.
        """
        if self.effective_parallel_mode != "distributed" or self.np <= 1:
            return values

        # Backend 1: explicit or auto-detected mpi4py communicator
        if self._mpi_comm is not None:
            if self._mpi_max_op is not None:
                res = self._mpi_comm.allreduce(list(values), op=self._mpi_max_op)
            else:
                res = self._mpi_comm.allreduce(list(values))
            return tuple(int(round(v)) for v in res)

        # Backend 2: built-in OpenSeesPy MPI commands (no mpi4py required)
        if all(hasattr(self.ops, fn) for fn in ("send", "recv", "Bcast")):
            fvals = [float(v) for v in values]
            if self.pid == 0:
                acc = list(fvals)
                for src in range(1, self.np):
                    rec = _as_float_list(self.ops.recv("-pid", src))
                    for i in range(min(len(acc), len(rec))):
                        if rec[i] > acc[i]:
                            acc[i] = rec[i]
                self.ops.Bcast(*acc)
                return tuple(int(round(v)) for v in acc)
            self.ops.send("-pid", 0, *fvals)
            rec = _as_float_list(self.ops.Bcast())
            return tuple(int(round(v)) for v in rec[: len(values)])

        return values

    def _mpi_sync_status(self, local_ok: int) -> int:
        """Ensure every rank agrees on step success/failure (prevents MPI deadlock)."""
        if self.effective_parallel_mode != "distributed" or self.np <= 1:
            return local_ok
        failed = 1 if local_ok != 0 else 0
        mag = abs(local_ok) if local_ok != 0 else 0
        any_failed, max_mag = self._mpi_allreduce_max((failed, mag))
        if any_failed == 0:
            return 0
        return -max(1, max_mag)

    def _mpi_sync_step_metrics(self, num_iter: int, after_err: int) -> Tuple[int, int]:
        """Synchronize ``(num_iter, after_err)`` across ranks so step factors remain bit-identical."""
        if self.effective_parallel_mode != "distributed" or self.np <= 1:
            return num_iter, after_err
        err_flag = 1 if after_err != 0 else 0
        g_iter, g_err = self._mpi_allreduce_max((int(num_iter), err_flag))
        return g_iter, g_err

    def add_hook(
        self,
        *,
        on_before: Optional[Callable[[StepState], Any]] = None,
        on_after: Optional[Callable[[StepState], Any]] = None,
    ) -> None:
        """Register additional callbacks invoked before or after each step."""
        if on_before is not None:
            self.on_before_step.append(on_before)
        if on_after is not None:
            self.on_after_step.append(on_after)

    def _log(self, msg: str) -> None:
        if not self.config.verbose:
            return
        if self.effective_parallel_mode == "distributed" and self.pid != 0:
            return
        prefix = f"[rank {self.pid}] " if (self.effective_parallel_mode == "independent" and self.np > 1) else ""
        text = f"{prefix}{msg}"
        if self.config.logger is not None:
            self.config.logger(text)
        else:
            print(text, flush=True)

    def _apply_primary_controls(self) -> None:
        if self.config.primary_algorithm is not None:
            self.config.primary_algorithm.apply(self.ops)
        if self.config.primary_test is not None:
            self.ops.test(*self.config.primary_test)

    def _attempt_step(self, analyze_fn: Callable[[], int]) -> Tuple[int, str]:
        """Try one step with primary algorithm, then optional fallbacks & relaxed tol."""
        cfg = self.config
        used_label = cfg.primary_algorithm.label() if cfg.primary_algorithm else "current"
        ok = self._mpi_sync_status(int(analyze_fn()))
        if ok == 0:
            return 0, used_label

        # Fallback algorithms at the same step size
        if cfg.fallback_algorithms:
            for alt in cfg.fallback_algorithms:
                try:
                    alt.apply(self.ops)
                except Exception:
                    continue
                ok = self._mpi_sync_status(int(analyze_fn()))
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
                ok = self._mpi_sync_status(int(analyze_fn()))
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
        """STKO factor update after a converged step."""
        cfg = self.config
        if not cfg.adaptive:
            return factor, False

        min_fi = cfg.effective_min_factor_increment()
        safe_iter = max(1, num_iter)

        if after_err != 0:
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
# 1. Adaptive Load Control Analysis (STKO template_lc_rev.tcl)
# ---------------------------------------------------------------------------

class AdaptiveLoadControl(_AdaptiveRunnerBase):
    """Adaptive static load-control solver mirroring STKO ``template_lc_rev.tcl``.

    Parameters
    ----------
    total_duration : float
        Total load factor / pseudo-time duration (typically ``1.0``).
    initial_num_incr : int, optional
        Number of initial increments (``dlambda_0 = total_duration / initial_num_incr``).
    initial_dlambda : float, optional
        Explicit initial load factor increment (alternative to ``initial_num_incr``).
    integrator_name : str
        Static integrator name (default ``"LoadControl"``).
    extra_integrator_args : tuple, optional
        Extra arguments appended after ``dlambda`` to ``ops.integrator(...)``.
    ops : module, optional
        OpenSeesPy module. Defaults to ``openseespy.opensees``.
    """

    def __init__(
        self,
        total_duration: float = 1.0,
        *,
        initial_num_incr: Optional[int] = None,
        initial_dlambda: Optional[float] = None,
        integrator_name: str = "LoadControl",
        extra_integrator_args: Tuple[Any, ...] = (),
        ops: Any = None,
        config: Optional[AdaptiveConfig] = None,
        preset: Optional[str] = None,
        stage: int = 1,
        on_before_step: Optional[Sequence[Callable[[StepState], Any]]] = None,
        on_after_step: Optional[Sequence[Callable[[StepState], Any]]] = None,
        record_history: bool = False,
    ) -> None:
        super().__init__(
            ops=ops,
            config=config,
            preset=preset,
            stage=stage,
            on_before_step=on_before_step,
            on_after_step=on_after_step,
            record_history=record_history,
        )
        if total_duration <= 0.0:
            raise ValueError("total_duration must be > 0")
        if initial_dlambda is not None:
            if initial_dlambda <= 0.0:
                raise ValueError("initial_dlambda must be > 0")
            self.initial_dt = float(initial_dlambda)
        else:
            n_inc = 10 if initial_num_incr is None else int(initial_num_incr)
            if n_inc <= 0:
                raise ValueError("initial_num_incr must be > 0")
            self.initial_dt = float(total_duration) / float(n_inc)

        self.total_duration = float(total_duration)
        self.integrator_name = integrator_name
        self.extra_integrator_args = tuple(extra_integrator_args)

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
        alg_counts: Dict[str, int] = {}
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
                    algorithm_counts=alg_counts,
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
                alg_counts[alg_used] = alg_counts.get(alg_used, 0) + 1

                after_err = self._run_after_hooks(state)
                num_iter, after_err = self._mpi_sync_step_metrics(num_iter, after_err)
                state.num_iter = num_iter
                max_iter_seen = max(max_iter_seen, num_iter)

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
                        algorithm_counts=alg_counts,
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
                        algorithm_counts=alg_counts,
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
            algorithm_counts=alg_counts,
            history=history,
        )


# ---------------------------------------------------------------------------
# 2. Adaptive Displacement Control (STKO template_dc_rev.tcl)
# ---------------------------------------------------------------------------

class AdaptiveDisplacementControl(_AdaptiveRunnerBase):
    """Adaptive monotonic or cyclic displacement-control solver mirroring STKO ``template_dc_rev.tcl``.

    Automatically selects ``ParallelDisplacementControl`` when ``ops.getNP() > 1``
    (unless overridden via ``integrator_name``) and ``DisplacementControl`` in serial.
    """

    def __init__(
        self,
        control_node: int,
        control_dof: int,
        target_disps: Sequence[float],
        trial_disp_incr: float,
        *,
        pseudo_times: Optional[Sequence[float]] = None,
        integrator_name: Optional[str] = None,
        ops: Any = None,
        config: Optional[AdaptiveConfig] = None,
        preset: Optional[str] = None,
        stage: int = 1,
        on_before_step: Optional[Sequence[Callable[[StepState], Any]]] = None,
        on_after_step: Optional[Sequence[Callable[[StepState], Any]]] = None,
        record_history: bool = False,
    ) -> None:
        super().__init__(
            ops=ops,
            config=config,
            preset=preset,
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
                "ParallelDisplacementControl"
                if self.effective_parallel_mode == "distributed"
                else "DisplacementControl"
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
        alg_counts: Dict[str, int] = {}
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
            dU_tol = max(1.0e-12, abs(dU) * 1.0e-8)
            dT = DT / float(nsteps)

            self._log("=" * 70)
            self._log(f"CYCLE {cycle_idx}/{ncycles} : nsteps = {nsteps}; dU = {dU:.6g}; dT = {dT:.6g}")
            self._log("=" * 70)

            factor = 1.0
            du_cum = 0.0
            current_time = t_old

            while increment <= cfg.max_total_steps:
                if abs(du_cum - DU) <= max(1.0e-12, abs(DU) * 1.0e-9):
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
                    alg_counts[alg_used] = alg_counts.get(alg_used, 0) + 1

                    after_err = self._run_after_hooks(state)
                    num_iter, after_err = self._mpi_sync_step_metrics(num_iter, after_err)
                    state.num_iter = num_iter
                    max_iter_seen = max(max_iter_seen, num_iter)

                    if increment % max(1, cfg.print_every) == 0 or abs(du_cum - DU) <= max(1.0e-12, abs(DU) * 1.0e-9):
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
                            algorithm_counts=alg_counts,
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
                            algorithm_counts=alg_counts,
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
            algorithm_counts=alg_counts,
            history=history,
        )


# ---------------------------------------------------------------------------
# 3. Adaptive Transient Analysis (STKO template_trans_rev.tcl)
# ---------------------------------------------------------------------------

class AdaptiveTransient(_AdaptiveRunnerBase):
    """Adaptive (or fixed-step) transient analysis solver mirroring STKO ``template_trans_rev.tcl``.

    Parameters
    ----------
    total_duration : float
        Duration to advance (relative to start of this stage).
    initial_dt : float, optional
        Initial time increment. Provide either ``initial_dt`` or ``initial_num_incr``.
    initial_num_incr : int, optional
        Number of initial increments (``initial_dt = total_duration / initial_num_incr``).
    integrator : tuple, optional
        Optional integrator args applied once before stepping (e.g.
        ``("Newmark", 0.5, 0.25)``, ``("HHT", 0.9)``, ``("GS4", ...)``).
        If omitted, the caller's already-configured transient integrator is kept.
    ops : module, optional
        OpenSeesPy module. Defaults to ``openseespy.opensees``.
    """

    def __init__(
        self,
        total_duration: float,
        *,
        initial_dt: Optional[float] = None,
        initial_num_incr: Optional[int] = None,
        integrator: Optional[Tuple[Any, ...]] = None,
        ops: Any = None,
        config: Optional[AdaptiveConfig] = None,
        preset: Optional[str] = None,
        stage: int = 1,
        on_before_step: Optional[Sequence[Callable[[StepState], Any]]] = None,
        on_after_step: Optional[Sequence[Callable[[StepState], Any]]] = None,
        record_history: bool = False,
    ) -> None:
        super().__init__(
            ops=ops,
            config=config,
            preset=preset,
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
            if initial_num_incr is None or initial_num_incr <= 0:
                raise ValueError("initial_num_incr must be > 0")
            self.initial_dt = float(total_duration) / float(initial_num_incr)

        self.total_duration = float(total_duration)
        self.integrator = tuple(integrator) if integrator is not None else None

    def run(self) -> AnalysisResult:
        cfg = self.config
        self._apply_primary_controls()
        if self.integrator is not None:
            self.ops.integrator(*self.integrator)

        time_tol = abs(self.initial_dt) * 1.0e-8
        elapsed = 0.0
        factor = 1.0
        increment = 1
        retries = 0
        max_iter_seen = 0
        min_factor_seen = 1.0
        alg_counts: Dict[str, int] = {}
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
                    algorithm_counts=alg_counts,
                    history=history,
                )

            dt = self.initial_dt * factor
            if elapsed + dt > self.total_duration - time_tol:
                dt = self.total_duration - elapsed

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
                alg_counts[alg_used] = alg_counts.get(alg_used, 0) + 1

                after_err = self._run_after_hooks(state)
                num_iter, after_err = self._mpi_sync_step_metrics(num_iter, after_err)
                state.num_iter = num_iter
                max_iter_seen = max(max_iter_seen, num_iter)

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
                        algorithm_counts=alg_counts,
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
                        algorithm_counts=alg_counts,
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
            algorithm_counts=alg_counts,
            history=history,
        )


# ---------------------------------------------------------------------------
# 4. Adaptive Path-Following / Arc-Length Analysis
# ---------------------------------------------------------------------------

class AdaptiveArcLength(_AdaptiveRunnerBase):
    """Adaptive static path-following solver (``MinUnbalDispNorm``, ``ArcLength``, ``ArcLength1``, ``HSConstraint``).

    Preserves the C++ integrator's internal sign-tracking history (such as
    ``MinUnbalDispNorm -detCumulative``) across steps whenever the step factor
    is unchanged, and only re-initializes the integrator when the arc-length
    step size must be resized.

    Parameters
    ----------
    total_steps : int
        Number of converged path-following steps to execute.
    initial_arc_length : float
        Initial arc-length / load-factor parameter (``dLambda1`` for
        ``MinUnbalDispNorm``, ``s`` for ``ArcLength`` / ``ArcLength1`` / ``HSConstraint``).
    method : str
        Integrator type: ``"MinUnbalDispNorm"`` (default), ``"ArcLength"``,
        ``"ArcLength1"``, or ``"HSConstraint"``.
    alpha : float
        Scaling factor for ``ArcLength`` / ``ArcLength1`` (default ``1.0``).
    det_cumulative : bool
        For ``MinUnbalDispNorm``, pass ``"-detCumulative"`` for cumulative
        Clarke-Hancock determinant sign tracking (default ``False``).
    use_det : bool
        For ``MinUnbalDispNorm``, pass ``"-det"`` (ignored if ``det_cumulative=True``).
    extra_integrator_args : tuple, optional
        Optional extra arguments (e.g. ``(psi_u, psi_f, u_ref)`` for ``HSConstraint``).
    ops : module, optional
        OpenSeesPy module. Defaults to ``openseespy.opensees``.
    """

    _VALID_METHODS = ("MinUnbalDispNorm", "ArcLength", "ArcLength1", "HSConstraint")

    def __init__(
        self,
        total_steps: int,
        initial_arc_length: float,
        *,
        method: str = "MinUnbalDispNorm",
        alpha: float = 1.0,
        det_cumulative: bool = False,
        use_det: bool = False,
        extra_integrator_args: Tuple[Any, ...] = (),
        ops: Any = None,
        config: Optional[AdaptiveConfig] = None,
        preset: Optional[str] = None,
        stage: int = 1,
        on_before_step: Optional[Sequence[Callable[[StepState], Any]]] = None,
        on_after_step: Optional[Sequence[Callable[[StepState], Any]]] = None,
        record_history: bool = False,
    ) -> None:
        super().__init__(
            ops=ops,
            config=config,
            preset=preset,
            stage=stage,
            on_before_step=on_before_step,
            on_after_step=on_after_step,
            record_history=record_history,
        )
        if total_steps <= 0:
            raise ValueError("total_steps must be > 0")
        if initial_arc_length <= 0.0:
            raise ValueError("initial_arc_length must be > 0")
        if method not in self._VALID_METHODS:
            raise ValueError(
                f"Unknown arc-length method {method!r}. Expected one of: {', '.join(self._VALID_METHODS)}."
            )
        if self.effective_parallel_mode == "distributed" and self.np > 1:
            raise RuntimeError(
                "AdaptiveArcLength is not supported in parallel_mode='distributed' (np > 1) because "
                "OpenSees has no distributed arc-length integrator. Use AdaptiveDisplacementControl "
                "(ParallelDisplacementControl) for partitioned models, or set parallel_mode='independent' "
                "for embarrassingly parallel per-rank parameter sweeps."
            )

        self.total_steps = int(total_steps)
        self.initial_arc_length = float(initial_arc_length)
        self.method = method
        self.alpha = float(alpha)
        self.det_cumulative = bool(det_cumulative)
        self.use_det = bool(use_det)
        self.extra_integrator_args = tuple(extra_integrator_args)

    def _apply_integrator(self, s_adapt: float) -> None:
        cfg = self.config
        if self.method == "MinUnbalDispNorm":
            args: List[Any] = [
                "MinUnbalDispNorm",
                s_adapt,
                max(1, int(cfg.desired_iter)),
                s_adapt,
                s_adapt,
            ]
            if self.det_cumulative:
                args.append("-detCumulative")
            elif self.use_det:
                args.append("-det")
            args.extend(self.extra_integrator_args)
            self.ops.integrator(*args)
        elif self.method in ("ArcLength", "ArcLength1"):
            self.ops.integrator(self.method, s_adapt, self.alpha, *self.extra_integrator_args)
        else:  # HSConstraint
            self.ops.integrator("HSConstraint", s_adapt, *self.extra_integrator_args)

    def run(self) -> AnalysisResult:
        cfg = self.config
        self._apply_primary_controls()

        factor = 1.0
        applied_factor: Optional[float] = None
        completed_steps = 0
        retries = 0
        max_iter_seen = 0
        min_factor_seen = 1.0
        alg_counts: Dict[str, int] = {}
        history: List[StepState] = []

        while completed_steps < self.total_steps and (completed_steps + retries) < cfg.max_total_steps:
            s_adapt = self.initial_arc_length * factor
            if applied_factor is None or abs(factor - applied_factor) > 1.0e-12:
                self._apply_integrator(s_adapt)
                applied_factor = factor

            try:
                cur_lambda = float(self.ops.getTime())
            except Exception:
                cur_lambda = 0.0

            increment = completed_steps + 1
            state = StepState(
                stage=self.stage,
                cycle=1,
                increment=increment,
                time=cur_lambda,
                dt=s_adapt,
                initial_dt=self.initial_arc_length,
                total_duration=float(self.total_steps),
                percentage=float(completed_steps) / float(self.total_steps),
                factor=factor,
                pid=self.pid,
                np=self.np,
            )
            self._run_before_hooks(state)

            ok, alg_used = self._attempt_step(lambda: self.ops.analyze(1))
            state.status = ok
            state.algorithm_used = alg_used

            if ok == 0:
                completed_steps += 1
                num_iter, err_norm = _read_test_stats(self.ops)
                try:
                    cur_lambda = float(self.ops.getTime())
                except Exception:
                    cur_lambda = state.time
                state.time = cur_lambda
                state.num_iter = num_iter
                state.error_norm = err_norm
                state.percentage = float(completed_steps) / float(self.total_steps)
                max_iter_seen = max(max_iter_seen, num_iter)
                alg_counts[alg_used] = alg_counts.get(alg_used, 0) + 1

                after_err = self._run_after_hooks(state)

                if completed_steps % max(1, cfg.print_every) == 0 or completed_steps == self.total_steps:
                    self._log(
                        f"Step: {completed_steps:6d}/{self.total_steps} | s: {s_adapt:10.4e} "
                        f"| Lambda: {cur_lambda:10.4e} | Iterations: {num_iter:4d} "
                        f"| Norm: {err_norm:8.3e} | Progress: {state.percentage * 100.0:7.3f} %"
                    )
                if self.record_history:
                    history.append(state)

                factor, _ = self._adapt_factor_on_success(factor, num_iter, after_err)
                min_factor_seen = min(min_factor_seen, factor)
            else:
                retries += 1
                if not cfg.adaptive:
                    msg = f"ERROR: fixed-step {self.method} failed at step {increment}"
                    self._log(msg)
                    if cfg.raise_on_failure:
                        raise RuntimeError(msg)
                    return AnalysisResult(
                        converged=False,
                        completed_time=cur_lambda,
                        target_time=float(self.total_steps),
                        total_increments=completed_steps,
                        total_retries=retries,
                        max_iterations_seen=max_iter_seen,
                        min_factor_seen=min_factor_seen,
                        message=msg,
                        algorithm_counts=alg_counts,
                        history=history,
                    )
                factor = self._adapt_factor_on_failure(factor)
                min_factor_seen = min(min_factor_seen, factor)
                if factor < cfg.min_factor:
                    msg = (
                        f"ERROR: current factor is less than minimum allowed "
                        f"({factor:.6g} < {cfg.min_factor:.6g}) at {self.method} step {increment}"
                    )
                    self._log(msg)
                    if cfg.raise_on_failure:
                        raise RuntimeError(msg)
                    return AnalysisResult(
                        converged=False,
                        completed_time=cur_lambda,
                        target_time=float(self.total_steps),
                        total_increments=completed_steps,
                        total_retries=retries,
                        max_iterations_seen=max_iter_seen,
                        min_factor_seen=min_factor_seen,
                        message=msg,
                        algorithm_counts=alg_counts,
                        history=history,
                    )

        try:
            final_lambda = float(self.ops.getTime())
        except Exception:
            final_lambda = 0.0

        converged = completed_steps >= self.total_steps
        msg = "SUCCESS" if converged else f"ERROR: exceeded max_total_steps ({cfg.max_total_steps})"
        if not converged and cfg.raise_on_failure:
            raise RuntimeError(msg)
        if converged:
            self._log(f"Target step count reached ({completed_steps} steps, Lambda = {final_lambda:.6g})\nSUCCESS.")
        return AnalysisResult(
            converged=converged,
            completed_time=final_lambda,
            target_time=float(self.total_steps),
            total_increments=completed_steps,
            total_retries=retries,
            max_iterations_seen=max_iter_seen,
            min_factor_seen=min_factor_seen,
            message=msg,
            algorithm_counts=alg_counts,
            history=history,
        )


# ---------------------------------------------------------------------------
# High-level convenience functions
# ---------------------------------------------------------------------------

def analyze_load_control(
    total_duration: float = 1.0,
    *,
    initial_num_incr: Optional[int] = None,
    initial_dlambda: Optional[float] = None,
    integrator_name: str = "LoadControl",
    extra_integrator_args: Tuple[Any, ...] = (),
    preset: str = "stko",
    config: Optional[AdaptiveConfig] = None,
    algorithm: Optional[Union[str, AlgorithmSpec, Sequence[Any]]] = None,
    test: Optional[Tuple[Any, ...]] = None,
    verbose: Optional[bool] = None,
    raise_on_failure: Optional[bool] = None,
    print_every: Optional[int] = None,
    parallel_mode: Optional[str] = None,
    mpi_comm: Any = None,
    ops: Any = None,
    stage: int = 1,
    on_before_step: Optional[Sequence[Callable[[StepState], Any]]] = None,
    on_after_step: Optional[Sequence[Callable[[StepState], Any]]] = None,
    record_history: bool = False,
) -> AnalysisResult:
    """Run an adaptive static load-control analysis and return :class:`AnalysisResult`."""
    cfg = _resolve_config(
        config,
        preset,
        algorithm=algorithm,
        test=test,
        verbose=verbose,
        raise_on_failure=raise_on_failure,
        print_every=print_every,
        parallel_mode=parallel_mode,
        mpi_comm=mpi_comm,
    )
    return AdaptiveLoadControl(
        total_duration,
        initial_num_incr=initial_num_incr,
        initial_dlambda=initial_dlambda,
        integrator_name=integrator_name,
        extra_integrator_args=extra_integrator_args,
        ops=ops,
        config=cfg,
        stage=stage,
        on_before_step=on_before_step,
        on_after_step=on_after_step,
        record_history=record_history,
    ).run()


def analyze_displacement_control(
    control_node: int,
    control_dof: int,
    target_disps: Sequence[float],
    trial_disp_incr: float,
    *,
    pseudo_times: Optional[Sequence[float]] = None,
    integrator_name: Optional[str] = None,
    preset: str = "stko",
    config: Optional[AdaptiveConfig] = None,
    algorithm: Optional[Union[str, AlgorithmSpec, Sequence[Any]]] = None,
    test: Optional[Tuple[Any, ...]] = None,
    verbose: Optional[bool] = None,
    raise_on_failure: Optional[bool] = None,
    print_every: Optional[int] = None,
    parallel_mode: Optional[str] = None,
    mpi_comm: Any = None,
    ops: Any = None,
    stage: int = 1,
    on_before_step: Optional[Sequence[Callable[[StepState], Any]]] = None,
    on_after_step: Optional[Sequence[Callable[[StepState], Any]]] = None,
    record_history: bool = False,
) -> AnalysisResult:
    """Run an adaptive monotonic or cyclic displacement-control analysis."""
    cfg = _resolve_config(
        config,
        preset,
        algorithm=algorithm,
        test=test,
        verbose=verbose,
        raise_on_failure=raise_on_failure,
        print_every=print_every,
        parallel_mode=parallel_mode,
        mpi_comm=mpi_comm,
    )
    return AdaptiveDisplacementControl(
        control_node,
        control_dof,
        target_disps,
        trial_disp_incr,
        pseudo_times=pseudo_times,
        integrator_name=integrator_name,
        ops=ops,
        config=cfg,
        stage=stage,
        on_before_step=on_before_step,
        on_after_step=on_after_step,
        record_history=record_history,
    ).run()


def analyze_transient(
    total_duration: float,
    *,
    initial_dt: Optional[float] = None,
    initial_num_incr: Optional[int] = None,
    integrator: Optional[Tuple[Any, ...]] = None,
    preset: str = "stko",
    config: Optional[AdaptiveConfig] = None,
    algorithm: Optional[Union[str, AlgorithmSpec, Sequence[Any]]] = None,
    test: Optional[Tuple[Any, ...]] = None,
    verbose: Optional[bool] = None,
    raise_on_failure: Optional[bool] = None,
    print_every: Optional[int] = None,
    parallel_mode: Optional[str] = None,
    mpi_comm: Any = None,
    ops: Any = None,
    stage: int = 1,
    on_before_step: Optional[Sequence[Callable[[StepState], Any]]] = None,
    on_after_step: Optional[Sequence[Callable[[StepState], Any]]] = None,
    record_history: bool = False,
) -> AnalysisResult:
    """Run an adaptive nonlinear dynamic transient analysis."""
    cfg = _resolve_config(
        config,
        preset,
        algorithm=algorithm,
        test=test,
        verbose=verbose,
        raise_on_failure=raise_on_failure,
        print_every=print_every,
        parallel_mode=parallel_mode,
        mpi_comm=mpi_comm,
    )
    return AdaptiveTransient(
        total_duration,
        initial_dt=initial_dt,
        initial_num_incr=initial_num_incr,
        integrator=integrator,
        ops=ops,
        config=cfg,
        stage=stage,
        on_before_step=on_before_step,
        on_after_step=on_after_step,
        record_history=record_history,
    ).run()


def analyze_arc_length(
    total_steps: int,
    initial_arc_length: float,
    *,
    method: str = "MinUnbalDispNorm",
    alpha: float = 1.0,
    det_cumulative: bool = False,
    use_det: bool = False,
    extra_integrator_args: Tuple[Any, ...] = (),
    preset: str = "stko",
    config: Optional[AdaptiveConfig] = None,
    algorithm: Optional[Union[str, AlgorithmSpec, Sequence[Any]]] = None,
    test: Optional[Tuple[Any, ...]] = None,
    verbose: Optional[bool] = None,
    raise_on_failure: Optional[bool] = None,
    print_every: Optional[int] = None,
    parallel_mode: Optional[str] = None,
    mpi_comm: Any = None,
    ops: Any = None,
    stage: int = 1,
    on_before_step: Optional[Sequence[Callable[[StepState], Any]]] = None,
    on_after_step: Optional[Sequence[Callable[[StepState], Any]]] = None,
    record_history: bool = False,
) -> AnalysisResult:
    """Run an adaptive static path-following (arc-length / MinUnbalDispNorm) analysis."""
    cfg = _resolve_config(
        config,
        preset,
        algorithm=algorithm,
        test=test,
        verbose=verbose,
        raise_on_failure=raise_on_failure,
        print_every=print_every,
        parallel_mode=parallel_mode,
        mpi_comm=mpi_comm,
    )
    return AdaptiveArcLength(
        total_steps,
        initial_arc_length,
        method=method,
        alpha=alpha,
        det_cumulative=det_cumulative,
        use_det=use_det,
        extra_integrator_args=extra_integrator_args,
        ops=ops,
        config=cfg,
        stage=stage,
        on_before_step=on_before_step,
        on_after_step=on_after_step,
        record_history=record_history,
    ).run()
