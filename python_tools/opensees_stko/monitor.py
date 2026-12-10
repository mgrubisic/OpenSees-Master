"""
monitor.py
==========
Pure-Python translation of ASDEA STKO's ``opensees/analysis_steps/Misc_commands/monitor.py``
for **OpenSeesPy** and **OpenSeesPy-MP** (no ``PyMpc`` required).

Writes 100% ``STKOMonitor``-compatible files on disk during analysis:

* ``<name>.plt`` — tab-separated ``X\\tY`` rows (one file per :class:`PlotMonitor`)
* ``STKO_monitor_statistics.stats`` — space-separated
  ``increment dt time num_iter error_norm percentage``
* ``STKO_time_monitor.tim`` — two-line start / current Unix timestamp

MPI partition-boundary aggregation
----------------------------------
Mirrors Massimo Petracca's parallel monitor logic:

* When a monitored node exists on multiple MPI partitions (e.g. a partition
  interface node), **forces / reactions** (``nodeReaction``) are **SUMMED**
  across partitions, while **kinematics** (``nodeDisp``, ``nodeVel``,
  ``nodeAccel``) are **AVERAGED** across the partitions that own the node.
* All file I/O is performed exclusively on rank 0.
"""

from __future__ import annotations

import os
import time as _time
from dataclasses import dataclass
from typing import Any, Callable, Dict, List, Optional, Sequence, Tuple


# Mapping identical to STKO monitor.py (_monitor_globals)
COMP_TRANSLATION = {"X": 1, "Y": 2, "Z": 3, 1: 1, 2: 2, 3: 3}
COMP_ROTATION = {"X": 4, "Y": 5, "Z": 6, 4: 4, 5: 5, 6: 6}

RESULT_SPEC: Dict[str, Tuple[str, Dict[Any, int], str]] = {
    # name: (ops_getter_name, component_map, mpi_boundary_op)
    "Displacement":         ("nodeDisp",     COMP_TRANSLATION, "avg"),
    "Rotation":             ("nodeDisp",     COMP_ROTATION,    "avg"),
    "Velocity":             ("nodeVel",      COMP_TRANSLATION, "avg"),
    "Angular Velocity":     ("nodeVel",      COMP_ROTATION,    "avg"),
    "Acceleration":         ("nodeAccel",    COMP_TRANSLATION, "avg"),
    "Angular Acceleration": ("nodeAccel",    COMP_ROTATION,    "avg"),
    "Reaction Force":       ("nodeReaction", COMP_TRANSLATION, "sum"),
    "Reaction Moment":      ("nodeReaction", COMP_ROTATION,    "sum"),
}

VALID_OPERATIONS = ("Sum", "Average", "Maximum", "Minimum")


def _try_mpi_comm(ops: Any):
    try:
        np_ = int(ops.getNP())
        pid = int(ops.getPID())
    except Exception:
        return None, 0, 1
    if np_ <= 1:
        return None, 0, 1
    try:
        from mpi4py import MPI
        return MPI.COMM_WORLD, pid, np_
    except ImportError:
        return None, pid, np_


@dataclass
class MonitorAxis:
    """Definition of one axis (X or Y) of a :class:`PlotMonitor`.

    ``kind`` may be:
    * ``"Pseudo Time"`` — domain time from ``ops.getTime()``
    * ``"Time Step ID"`` — monotonic step counter across stages
    * ``"Custom"`` — user callable ``custom_fn(ops, state) -> float``
    * Any nodal result key from :data:`RESULT_SPEC` (e.g. ``"Displacement"``,
      ``"Reaction Force"``, ``"Acceleration"``), combined across ``nodes``
      using ``operation`` (``"Sum"``, ``"Average"``, ``"Maximum"``, ``"Minimum"``),
      then transformed as ``scale * value + add``.
    """

    kind: str = "Pseudo Time"
    nodes: Sequence[int] = ()
    component: Any = "X"  # "X"|"Y"|"Z" or 1-based DOF int
    operation: str = "Sum"
    scale: float = 1.0
    add: float = 0.0
    custom_fn: Optional[Callable[[Any, Any], float]] = None

    def validate(self) -> None:
        if self.kind in ("Pseudo Time", "Time Step ID"):
            return
        if self.kind == "Custom":
            if self.custom_fn is None:
                raise ValueError("MonitorAxis(kind='Custom') requires custom_fn")
            return
        if self.kind not in RESULT_SPEC:
            raise ValueError(
                f"Unknown MonitorAxis kind '{self.kind}'. Valid: Pseudo Time, Time Step ID, "
                f"Custom, {', '.join(RESULT_SPEC.keys())}"
            )
        if not self.nodes:
            raise ValueError(f"MonitorAxis(kind='{self.kind}') requires at least one node tag")
        if self.operation not in VALID_OPERATIONS:
            raise ValueError(f"operation must be one of {VALID_OPERATIONS}")
        _, cmap, _ = RESULT_SPEC[self.kind]
        if self.component not in cmap and not isinstance(self.component, int):
            raise ValueError(f"Invalid component '{self.component}' for '{self.kind}'")

    def resolved_dof(self) -> int:
        _, cmap, _ = RESULT_SPEC[self.kind]
        if self.component in cmap:
            return int(cmap[self.component])
        return int(self.component)


class PlotMonitor:
    """Writes a two-column ``<name>.plt`` file (``X\\tY``) compatible with ``STKOMonitor``."""

    def __init__(
        self,
        ops: Any,
        name: str,
        x_axis: MonitorAxis,
        y_axis: MonitorAxis,
        *,
        out_dir: str = ".",
        flush_every: int = 1,
        keep_in_memory: bool = True,
    ) -> None:
        x_axis.validate()
        y_axis.validate()
        self.ops = ops
        self.name = name
        self.x_axis = x_axis
        self.y_axis = y_axis
        self.out_dir = out_dir
        self.filepath = os.path.join(
            out_dir, name if name.endswith(".plt") else f"{name}.plt"
        )
        self.flush_every = max(1, int(flush_every))
        self.keep_in_memory = bool(keep_in_memory)

        self.comm, self.pid, self.np = _try_mpi_comm(ops)
        self._local_nodes = set(int(n) for n in ops.getNodeTags())

        # Monotonic step counter across stages (matches STKO monitor.py:453-463)
        self._prev_stage_offset = 0
        self._prev_step_id = 0
        self._prev_step_val = 0
        self._writes = 0

        self.x_values: List[float] = []
        self.y_values: List[float] = []

        self._fh = None
        if self.pid == 0:
            os.makedirs(self.out_dir, exist_ok=True)
            self._fh = open(self.filepath, "w", encoding="utf-8", newline="\n")

    def _eval_nodal_scalar(self, getter_name: str, node: int, dof: int, boundary_op: str) -> float:
        has_local = node in self._local_nodes
        local_val = 0.0
        local_cnt = 0
        if has_local:
            try:
                local_val = float(getattr(self.ops, getter_name)(node, dof))
                local_cnt = 1
            except Exception:
                local_val = 0.0
                local_cnt = 0
        if self.comm is None or self.np <= 1:
            return local_val
        from mpi4py import MPI
        total_val = float(self.comm.allreduce(local_val, op=MPI.SUM))
        if boundary_op == "sum":
            return total_val
        total_cnt = int(self.comm.allreduce(local_cnt, op=MPI.SUM))
        return total_val / float(total_cnt) if total_cnt > 0 else 0.0

    def _eval_axis(self, axis: MonitorAxis, state: Any) -> float:
        if axis.kind == "Pseudo Time":
            try:
                val = float(self.ops.getTime())
            except Exception:
                val = float(getattr(state, "time", 0.0))
            return axis.scale * val + axis.add

        if axis.kind == "Time Step ID":
            inc = int(getattr(state, "increment", self._prev_step_id + 1))
            if inc < self._prev_step_id:
                self._prev_stage_offset = self._prev_step_val
            val = float(inc + self._prev_stage_offset)
            self._prev_step_id = inc
            self._prev_step_val = int(val)
            return axis.scale * val + axis.add

        if axis.kind == "Custom":
            val = float(axis.custom_fn(self.ops, state))
            return axis.scale * val + axis.add

        getter_name, _, boundary_op = RESULT_SPEC[axis.kind]
        if getter_name == "nodeReaction":
            try:
                self.ops.reactions()
            except Exception:
                pass
        dof = axis.resolved_dof()

        node_vals = [
            self._eval_nodal_scalar(getter_name, int(n), dof, boundary_op)
            for n in axis.nodes
        ]
        if axis.operation == "Sum":
            agg = sum(node_vals)
        elif axis.operation == "Average":
            agg = sum(node_vals) / float(len(node_vals))
        elif axis.operation == "Maximum":
            agg = max(node_vals)
        elif axis.operation == "Minimum":
            agg = min(node_vals)
        else:
            raise ValueError(f"Unsupported operation: {axis.operation}")

        return axis.scale * agg + axis.add

    def update(self, state: Any = None) -> Tuple[float, float]:
        x = self._eval_axis(self.x_axis, state)
        y = self._eval_axis(self.y_axis, state)
        if self.pid == 0:
            if self.keep_in_memory:
                self.x_values.append(x)
                self.y_values.append(y)
            if self._fh is not None:
                self._fh.write(f"{x:.10e}\t{y:.10e}\n")
                self._writes += 1
                if self._writes % self.flush_every == 0:
                    self._fh.flush()
        return x, y

    def __call__(self, state: Any) -> int:
        self.update(state)
        return 0

    def close(self) -> None:
        if self._fh is not None:
            self._fh.flush()
            self._fh.close()
            self._fh = None


class StatisticsMonitor:
    """Writes ``STKO_monitor_statistics.stats`` (rank 0 only)."""

    def __init__(self, out_dir: str = ".", filename: str = "STKO_monitor_statistics.stats") -> None:
        self.filepath = os.path.join(out_dir, filename)
        self._out_dir = out_dir
        self._fh = None

    def update(self, state: Any) -> None:
        if int(getattr(state, "pid", 0)) != 0:
            return
        if self._fh is None:
            os.makedirs(self._out_dir, exist_ok=True)
            self._fh = open(self.filepath, "w", encoding="ascii", newline="\n")
        self._fh.write(
            f"{state.increment} {state.dt:.10e} {state.time:.10e} "
            f"{state.num_iter} {state.error_norm:.10e} {state.percentage:.10e}\n"
        )
        self._fh.flush()

    def __call__(self, state: Any) -> int:
        self.update(state)
        return 0

    def close(self) -> None:
        if self._fh is not None:
            self._fh.flush()
            self._fh.close()
            self._fh = None


class TimingMonitor:
    """Writes ``STKO_time_monitor.tim`` (start & current Unix epoch seconds, rank 0 only)."""

    def __init__(self, out_dir: str = ".", filename: str = "STKO_time_monitor.tim") -> None:
        self.filepath = os.path.join(out_dir, filename)
        self._out_dir = out_dir
        self.t0 = int(_time.time())

    def update(self, state: Any = None) -> None:
        if state is not None and int(getattr(state, "pid", 0)) != 0:
            return
        os.makedirs(self._out_dir, exist_ok=True)
        now = int(_time.time())
        with open(self.filepath, "w", encoding="ascii", newline="\n") as fh:
            fh.write(f"{self.t0}\n{now}\n")

    def __call__(self, state: Any) -> int:
        self.update(state)
        return 0

    def close(self) -> None:
        pass


class MonitorManager:
    """Bundle of plot, statistics, and timing monitors attachable as a single solver hook.

    Example
    -------
    .. code-block:: python

        monitors = MonitorManager(ops, out_dir="run_01")
        monitors.add_plot(
            "RoofDisp_vs_BaseShear",
            x_axis=MonitorAxis("Displacement", nodes=[10], component="X"),
            y_axis=MonitorAxis("Reaction Force", nodes=[1, 2], component="X", operation="Sum", scale=-1.0),
        )
        solver.add_hook(on_after=monitors)
    """

    def __init__(
        self,
        ops: Any,
        out_dir: str = ".",
        *,
        enable_statistics: bool = True,
        enable_timing: bool = True,
    ) -> None:
        self.ops = ops
        self.out_dir = out_dir
        self.plots: Dict[str, PlotMonitor] = {}
        self.statistics = StatisticsMonitor(out_dir) if enable_statistics else None
        self.timing = TimingMonitor(out_dir) if enable_timing else None

    def add_plot(
        self,
        name: str,
        x_axis: MonitorAxis,
        y_axis: MonitorAxis,
        *,
        flush_every: int = 1,
        keep_in_memory: bool = True,
    ) -> PlotMonitor:
        if name in self.plots:
            raise ValueError(f"Monitor '{name}' already registered (names must be unique).")
        pm = PlotMonitor(
            self.ops,
            name,
            x_axis,
            y_axis,
            out_dir=self.out_dir,
            flush_every=flush_every,
            keep_in_memory=keep_in_memory,
        )
        self.plots[name] = pm
        return pm

    def update(self, state: Any) -> None:
        for pm in self.plots.values():
            pm.update(state)
        if self.statistics is not None:
            self.statistics.update(state)
        if self.timing is not None:
            self.timing.update(state)

    def __call__(self, state: Any) -> int:
        self.update(state)
        return 0

    def close(self) -> None:
        for pm in self.plots.values():
            pm.close()
        if self.statistics is not None:
            self.statistics.close()
        if self.timing is not None:
            self.timing.close()

    def __enter__(self) -> "MonitorManager":
        return self

    def __exit__(self, exc_type, exc, tb) -> None:
        self.close()
