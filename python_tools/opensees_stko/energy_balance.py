"""
energy_balance.py
=================
Two complementary pieces for energy-balance verification in OpenSeesPy:

1. :class:`EnergyBalanceData` (and helpers) — pure-Python incremental reader
   for STKO ``.ebal`` CSV files, adapted directly from ASDEA's
   ``external_solvers_STKO/STKOMonitor/energy_balance_data.py`` (no Qt, no
   ``PyMpc``, no ``numpy`` required).
2. :class:`EnergyBalanceTracker` — pure-Python step-by-step energy balance
   evaluator for standard **OpenSeesPy** and **OpenSeesPy-MP** (where the
   proprietary ASDEA ``energyBalance`` C++ command is not compiled in).

   At every converged step, :class:`EnergyBalanceTracker` integrates:

   * **Kinetic energy** ``Kinetic`` = ``0.5 * sum(m_i * v_i^2) - E_k0``
   * **Input work** ``Input``:
     - For ``UniformExcitation`` (``ground_accel_fn`` provided):
       ``dW_in = -sum_i m_i * 0.5 * (a_g^{n-1} + a_g^n) * du_i``
     - For static / cyclic / applied nodal forces (``external_load_fn`` or
       reaction work on driven DOFs):
       ``dW_in = sum_i 0.5 * (P_i^{n-1} + P_i^n) * du_i``
   * **Internal work** ``Strain`` (recoverable + hysteretic internal element
     work integrated via ``ops.eleResponse(ele, 'force')`` or nodal resisting
     equilibrium ``R_int``), optionally decomposed by element groups into
     ``Dissipated:<group>`` when elastic unloading stiffness or custom group
     hooks are supplied.
   * **Rayleigh damping work** ``RayleighAlphaM`` (``alpha_m * m * v * du``)
     and ``RayleighBetaK`` (via ``ops.nodeResponse`` / Rayleigh force when
     available, or from incremental equilibrium).
   * **Energy balance error** ``Error = Input - (Kinetic + Strain + Damping + Dissipated)``.

   Rows are flushed immediately in the exact STKO ``.ebal`` CSV schema so both
   :class:`EnergyBalanceData` and ASDEA's ``STKOMonitor`` can read them live!
"""

from __future__ import annotations

import os
from typing import Any, Callable, Dict, Iterable, List, Optional, Sequence, Tuple

# ===========================================================================
# Part 1: STKO .ebal reader (adapted from ASDEA external_solvers_STKO)
# ===========================================================================

EXTENSION = ".ebal"
SIGNATURE = "Time,Input,Kinetic"

DAMPING_COLUMNS = ("RayleighAlphaM", "RayleighBetaK", "Modal", "Viscous")
STATE_COLUMNS = ("Strain", "Kinetic")
ACTIVATION_COLUMNS = ("Activation",)
NUMERICAL_COLUMNS = ("Implex",)
GROUP_PREFIX = "Dissipated:"

_SKIP_EXTENSIONS = frozenset((
    ".mpco", ".cdata", ".h5", ".hdf5", ".plt", ".pltbg", ".stats", ".tim",
    ".tcl", ".py", ".pyc", ".bat", ".sh", ".exe", ".dll", ".log", ".json",
    ".edp", ".scd", ".cae", ".png", ".jpg", ".pdf", ".zip",
))

LABELS = {
    "Input": "Input",
    "Kinetic": "Kinetic",
    "Strain": "Strain",
    "RayleighAlphaM": "Rayleigh αM",
    "RayleighBetaK": "Rayleigh βK",
    "Modal": "Modal damping",
    "Viscous": "Viscous",
    "Implex": "IMPL-EX error",
    "Activation": "Activation (staging)",
    "Dissipated": "Dissipated",
    "Error": "Error",
}


def file_name_for(name: Optional[str], default: str = "STKO_energy_balance") -> str:
    """Return *name* with ``.ebal`` added unless it already carries an extension."""
    cleaned = (name or "").strip() or default
    if not os.path.splitext(cleaned)[1]:
        cleaned += EXTENSION
    return cleaned


def label_of(column: str) -> str:
    if column.startswith(GROUP_PREFIX):
        return column[len(GROUP_PREFIX):]
    return LABELS.get(column, column)


def is_energy_balance_file(path: str) -> bool:
    """True if *path* is an ``.ebal`` file or starts with ``Time,Input,Kinetic``."""
    ext = os.path.splitext(path)[1].lower()
    if ext == EXTENSION:
        return True
    if ext in _SKIP_EXTENSIONS:
        return False
    try:
        with open(path, "rb") as f:
            head = f.read(len(SIGNATURE))
    except OSError:
        return False
    return head == SIGNATURE.encode("ascii")


def find_energy_balance_files(root: str, recursive: bool = True) -> List[str]:
    """Discover ``.ebal`` files under *root*, sorted."""
    out: List[str] = []
    if not os.path.isdir(root):
        return out
    if recursive:
        for base, _dirs, files in os.walk(root):
            for name in files:
                p = os.path.join(base, name)
                if is_energy_balance_file(p):
                    out.append(p)
    else:
        for name in os.listdir(root):
            p = os.path.join(root, name)
            if os.path.isfile(p) and is_energy_balance_file(p):
                out.append(p)
    return sorted(out)


class EnergyBalanceData:
    """Incremental reader for a single STKO ``.ebal`` CSV file."""

    def __init__(self, path: str) -> None:
        self.path = path
        self.columns: List[str] = []
        self.values: Dict[str, List[float]] = {}
        self._offset = 0

    def reset(self) -> None:
        self.columns = []
        self.values = {}
        self._offset = 0

    def load(self) -> int:
        """Read complete lines appended since the previous call; returns row count added."""
        try:
            size = os.path.getsize(self.path)
        except OSError:
            return 0
        if size < self._offset:
            self.reset()
        if size == self._offset:
            return 0
        with open(self.path, "rb") as f:
            f.seek(self._offset)
            chunk = f.read(size - self._offset)
        end = chunk.rfind(b"\n")
        if end < 0:
            return 0
        self._offset += end + 1
        added = 0
        for raw in chunk[:end].split(b"\n"):
            line = raw.decode("ascii", "replace").strip()
            if not line:
                continue
            if not self.columns:
                cols = [c.strip() for c in line.split(",")]
                if ",".join(cols[:3]) != SIGNATURE:
                    self.reset()
                    raise ValueError(
                        f"'{self.path}' is not an energy balance file: header does not start with {SIGNATURE}"
                    )
                self.columns = cols
                self.values = {c: [] for c in cols}
                continue
            fields = line.split(",")
            if len(fields) != len(self.columns):
                continue
            try:
                row = [float(x) for x in fields]
            except ValueError:
                continue
            for c, v in zip(self.columns, row):
                self.values[c].append(v)
            added += 1
        return added

    def rows(self) -> int:
        return len(self.values.get("Time", ()))

    def time(self) -> List[float]:
        return self.values.get("Time", [])

    def column(self, name: str) -> List[float]:
        return self.values.get(name, [])

    def groups(self) -> List[str]:
        return [c for c in self.columns if c.startswith(GROUP_PREFIX)]

    def is_zero(self, name: str, tol: float = 0.0) -> bool:
        return all(abs(v) <= tol for v in self.column(name))

    def max_abs_input(self) -> float:
        return max((abs(v) for v in self.column("Input")), default=0.0)

    def scale(self) -> float:
        m = self.max_abs_input()
        return m if m > 0.0 else 1.0

    def error_percent(self) -> List[float]:
        s = 100.0 / self.scale()
        return [v * s for v in self.column("Error")]

    def max_abs_error_percent(self) -> float:
        errs = self.error_percent()
        return max((abs(e) for e in errs), default=0.0)

    def summary(self) -> Dict[str, Any]:
        """Final row snapshot + max relative energy error (%)."""
        if self.rows() == 0:
            return {"rows": 0}
        last = {c: self.values[c][-1] for c in self.columns}
        last["rows"] = self.rows()
        last["max_abs_error_percent"] = self.max_abs_error_percent()
        return last


# ===========================================================================
# Part 2: Pure-Python OpenSeesPy / OpenSeesPy-MP Energy Balance Tracker
# ===========================================================================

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


def _safe_node_mass_vec(ops: Any, ntag: int, ndf: int) -> List[float]:
    masses = []
    for dof in range(1, ndf + 1):
        try:
            masses.append(float(ops.nodeMass(ntag, dof)))
        except Exception:
            masses.append(0.0)
    return masses


class EnergyBalanceTracker:
    """Incremental energy-balance tracker for OpenSeesPy & OpenSeesPy-MP.

    Designed to attach directly to :class:`~opensees_stko.adaptive.AdaptiveTransient`,
    :class:`~opensees_stko.adaptive.AdaptiveDisplacementControl`, or
    :class:`~opensees_stko.adaptive.AdaptiveLoadControl` via ``on_after_step``:

    .. code-block:: python

        ebal = EnergyBalanceTracker(
            ops,
            filepath="run.ebal",
            ground_accel_fn=lambda t: ops.getLoadFactor(1),
            ground_accel_dof=1,
            rayleigh_alpha_m=alpha_m,
            max_error_percent=5.0,   # optional adaptive error-control threshold
        )
        solver.add_hook(on_after=ebal)

    When ``max_error_percent`` is set and the relative balance error exceeds it,
    ``__call__(state)`` returns ``1`` so the adaptive solver automatically cuts
    the next time increment!
    """

    def __init__(
        self,
        ops: Any,
        filepath: Optional[str] = "STKO_energy_balance.ebal",
        *,
        node_tags: Optional[Sequence[int]] = None,
        element_tags: Optional[Sequence[int]] = None,
        element_groups: Optional[Dict[str, Sequence[int]]] = None,
        ground_accel_fn: Optional[Callable[[float], float]] = None,
        ground_accel_dof: int = 1,
        ground_accel_dofs: Optional[Dict[int, Callable[[float], float]]] = None,
        external_load_fn: Optional[Callable[[Any, float], Dict[int, Sequence[float]]]] = None,
        rayleigh_alpha_m: float = 0.0,
        rayleigh_beta_k: float = 0.0,
        track_rayleigh_forces: bool = False,
        max_error_percent: Optional[float] = None,
        flush_every: int = 1,
    ) -> None:
        self.ops = ops
        self.filepath = file_name_for(filepath) if filepath else None
        self.comm, self.pid, self.np = _try_mpi_comm(ops)

        self.node_tags = list(node_tags) if node_tags is not None else list(ops.getNodeTags())
        self.element_tags = (
            list(element_tags) if element_tags is not None else list(ops.getEleTags())
        )
        self.element_groups = {
            str(k): set(int(e) for e in v) for k, v in (element_groups or {}).items()
        }

        # Ground acceleration callables per 1-based DOF (for UniformExcitation)
        self.ground_accel_dofs: Dict[int, Callable[[float], float]] = {}
        if ground_accel_dofs:
            for d, fn in ground_accel_dofs.items():
                self.ground_accel_dofs[int(d)] = fn
        elif ground_accel_fn is not None:
            self.ground_accel_dofs[int(ground_accel_dof)] = ground_accel_fn

        self.external_load_fn = external_load_fn
        self.rayleigh_alpha_m = float(rayleigh_alpha_m)
        self.rayleigh_beta_k = float(rayleigh_beta_k)
        self.track_rayleigh_forces = bool(track_rayleigh_forces)
        self.max_error_percent = max_error_percent
        self.flush_every = max(1, int(flush_every))

        # Partition ownership weights so shared boundary nodes are not double-counted in MPI
        self._node_weight: Dict[int, float] = self._compute_node_weights()
        self._node_ndf: Dict[int, int] = {}
        self._node_mass: Dict[int, List[float]] = {}
        for n in self.node_tags:
            u0 = ops.nodeDisp(n)
            ndf = len(u0)
            self._node_ndf[n] = ndf
            self._node_mass[n] = _safe_node_mass_vec(ops, n, ndf)

        # Previous-step caches for trapezoidal work integration
        self._prev_disp: Dict[int, List[float]] = {n: list(ops.nodeDisp(n)) for n in self.node_tags}
        self._prev_vel: Dict[int, List[float]] = {n: list(ops.nodeVel(n)) for n in self.node_tags}
        self._prev_ele_force: Dict[int, Optional[List[float]]] = {}
        self._ele_nodes: Dict[int, List[int]] = {}
        for e in self.element_tags:
            try:
                self._ele_nodes[e] = list(ops.eleNodes(e))
            except Exception:
                self._ele_nodes[e] = []
            self._prev_ele_force[e] = self._read_ele_force(e)

        t0 = self._current_domain_time()
        self._prev_ag: Dict[int, float] = {
            d: float(fn(t0)) for d, fn in self.ground_accel_dofs.items()
        }
        self._prev_ext_loads: Dict[int, List[float]] = (
            {int(k): [float(x) for x in v] for k, v in self.external_load_fn(ops, t0).items()}
            if self.external_load_fn is not None
            else {}
        )
        self._prev_rayleigh: Dict[int, List[float]] = self._read_rayleigh_forces()

        # Baseline kinetic energy so Kinetic reports change since tracker start (STKO convention)
        self._ek0 = self._compute_kinetic_energy()

        # Cumulative energies
        self.input_energy = 0.0
        self.kinetic_energy = 0.0
        self.strain_energy = 0.0
        self.rayleigh_alpha_m_energy = 0.0
        self.rayleigh_beta_k_energy = 0.0
        self.modal_damping_energy = 0.0
        self.viscous_energy = 0.0
        self.implex_energy = 0.0
        self.activation_energy = 0.0
        self.dissipated_energy = 0.0
        self.group_work: Dict[str, float] = {k: 0.0 for k in self.element_groups}
        self.other_work = 0.0
        self.error_energy = 0.0
        self._max_abs_input = 0.0
        self._step_count = 0

        # Header & file initialization on rank 0
        self.columns = [
            "Time", "Input", "Kinetic", "Strain",
            "RayleighAlphaM", "RayleighBetaK", "Modal", "Viscous",
            "Implex", "Activation", "Dissipated", "Error",
        ]
        if self.element_groups:
            for gname in self.element_groups:
                self.columns.append(f"{GROUP_PREFIX}{gname}")
            self.columns.append(f"{GROUP_PREFIX}Other")

        self._fh = None
        if self.filepath and self.pid == 0:
            parent = os.path.dirname(self.filepath)
            if parent:
                os.makedirs(parent, exist_ok=True)
            self._fh = open(self.filepath, "w", encoding="ascii", newline="\n")
            self._fh.write(",".join(self.columns) + "\n")
            self._fh.flush()

    def _compute_node_weights(self) -> Dict[int, float]:
        if self.comm is None or self.np <= 1:
            return {n: 1.0 for n in self.node_tags}
        all_lists = self.comm.allgather(self.node_tags)
        counts: Dict[int, int] = {}
        for lst in all_lists:
            for n in lst:
                counts[n] = counts.get(n, 0) + 1
        return {n: 1.0 / float(counts.get(n, 1)) for n in self.node_tags}

    def _mpi_sum(self, value: float) -> float:
        if self.comm is None or self.np <= 1:
            return value
        from mpi4py import MPI
        return float(self.comm.allreduce(float(value), op=MPI.SUM))

    def _current_domain_time(self) -> float:
        try:
            return float(self.ops.getTime())
        except Exception:
            return 0.0

    def _read_ele_force(self, etag: int) -> Optional[List[float]]:
        try:
            f = self.ops.eleResponse(etag, "force")
            if f:
                return [float(x) for x in f]
        except Exception:
            pass
        return None

    def _read_rayleigh_forces(self) -> Dict[int, List[float]]:
        if not self.track_rayleigh_forces:
            return {}
        try:
            self.ops.reactions("-rayleigh")
        except Exception:
            return {}
        out: Dict[int, List[float]] = {}
        for n in self.node_tags:
            try:
                out[n] = [float(x) for x in self.ops.nodeReaction(n)]
            except Exception:
                out[n] = [0.0] * self._node_ndf[n]
        return out

    def _compute_kinetic_energy(self) -> float:
        ek_local = 0.0
        for n in self.node_tags:
            w = self._node_weight[n]
            v = self.ops.nodeVel(n)
            m = self._node_mass[n]
            for mi, vi in zip(m, v):
                ek_local += 0.5 * w * mi * (float(vi) ** 2)
        return self._mpi_sum(ek_local)

    def update(self, time_val: Optional[float] = None) -> Dict[str, float]:
        """Integrate energies over the just-converged step and write a row."""
        ops = self.ops
        t_now = self._current_domain_time() if time_val is None else float(time_val)

        cur_disp = {n: [float(x) for x in ops.nodeDisp(n)] for n in self.node_tags}
        cur_vel = {n: [float(x) for x in ops.nodeVel(n)] for n in self.node_tags}
        du_map = {
            n: [c - p for c, p in zip(cur_disp[n], self._prev_disp[n])]
            for n in self.node_tags
        }

        # 1. Kinetic energy change
        ek_now = self._compute_kinetic_energy()
        self.kinetic_energy = ek_now - self._ek0

        # 2. Input work (UniformExcitation seismic inertial input + external nodal loads)
        d_input_local = 0.0
        cur_ag = {d: float(fn(t_now)) for d, fn in self.ground_accel_dofs.items()}
        if cur_ag:
            for n in self.node_tags:
                w = self._node_weight[n]
                m = self._node_mass[n]
                du = du_map[n]
                for dof_1, ag_now in cur_ag.items():
                    idx = dof_1 - 1
                    if idx < len(m) and m[idx] != 0.0:
                        ag_avg = 0.5 * (self._prev_ag[dof_1] + ag_now)
                        d_input_local += -w * m[idx] * ag_avg * du[idx]

        cur_ext_loads: Dict[int, List[float]] = {}
        if self.external_load_fn is not None:
            cur_ext_loads = {
                int(k): [float(x) for x in v]
                for k, v in self.external_load_fn(ops, t_now).items()
            }
            for n, p_now in cur_ext_loads.items():
                if n not in du_map:
                    continue
                w = self._node_weight[n]
                p_prev = self._prev_ext_loads.get(n, [0.0] * len(p_now))
                du = du_map[n]
                for i in range(min(len(p_now), len(du))):
                    d_input_local += w * 0.5 * (p_prev[i] + p_now[i]) * du[i]

        self.input_energy += self._mpi_sum(d_input_local)
        self._max_abs_input = max(self._max_abs_input, abs(self.input_energy))

        # 3. Rayleigh alpha_M damping work: dW_am = alpha_M * m * v_avg * du
        d_am_local = 0.0
        if self.rayleigh_alpha_m != 0.0:
            for n in self.node_tags:
                w = self._node_weight[n]
                m = self._node_mass[n]
                du = du_map[n]
                vp = self._prev_vel[n]
                vc = cur_vel[n]
                for mi, v0, v1, dui in zip(m, vp, vc, du):
                    if mi != 0.0:
                        d_am_local += w * self.rayleigh_alpha_m * mi * 0.5 * (v0 + v1) * dui
        self.rayleigh_alpha_m_energy += self._mpi_sum(d_am_local)

        # Optional Rayleigh force tracking (if supported & enabled)
        cur_rayleigh = self._read_rayleigh_forces()
        if cur_rayleigh:
            d_ray_total = 0.0
            for n, r_now in cur_rayleigh.items():
                r_prev = self._prev_rayleigh.get(n, [0.0] * len(r_now))
                du = du_map[n]
                for i in range(min(len(r_now), len(du))):
                    d_ray_total += 0.5 * (r_prev[i] + r_now[i]) * du[i]
            d_ray_global = self._mpi_sum(d_ray_total)
            self.rayleigh_beta_k_energy += d_ray_global - self._mpi_sum(d_am_local)

        # 4. Internal element work: dW_int = 0.5 * (f_prev + f_now) . du_ele
        d_int_local = 0.0
        d_group_local: Dict[str, float] = {k: 0.0 for k in self.element_groups}
        d_other_local = 0.0
        for e in self.element_tags:
            f_now = self._read_ele_force(e)
            f_prev = self._prev_ele_force.get(e)
            self._prev_ele_force[e] = f_now
            if f_now is None or f_prev is None or len(f_now) != len(f_prev):
                continue
            nodes = self._ele_nodes.get(e, [])
            du_ele: List[float] = []
            for n in nodes:
                if n in du_map:
                    du_ele.extend(du_map[n])
            if len(du_ele) != len(f_now):
                continue
            dw_e = 0.0
            for fp, fn_, dui in zip(f_prev, f_now, du_ele):
                dw_e += 0.5 * (fp + fn_) * dui
            d_int_local += dw_e
            if self.element_groups:
                matched = False
                for gname, gset in self.element_groups.items():
                    if e in gset:
                        d_group_local[gname] += dw_e
                        matched = True
                if not matched:
                    d_other_local += dw_e

        self.strain_energy += self._mpi_sum(d_int_local)
        if self.element_groups:
            for gname in self.element_groups:
                self.group_work[gname] += self._mpi_sum(d_group_local[gname])
            self.other_work += self._mpi_sum(d_other_local)

        # 5. Balance residual
        total_accounted = (
            self.kinetic_energy
            + self.strain_energy
            + self.rayleigh_alpha_m_energy
            + self.rayleigh_beta_k_energy
            + self.modal_damping_energy
            + self.viscous_energy
            + self.implex_energy
            + self.activation_energy
            + self.dissipated_energy
        )
        self.error_energy = self.input_energy - total_accounted

        # Update step caches
        self._prev_disp = cur_disp
        self._prev_vel = cur_vel
        self._prev_ag = cur_ag
        self._prev_ext_loads = cur_ext_loads
        self._prev_rayleigh = cur_rayleigh
        self._step_count += 1

        row_dict = {
            "Time": t_now,
            "Input": self.input_energy,
            "Kinetic": self.kinetic_energy,
            "Strain": self.strain_energy,
            "RayleighAlphaM": self.rayleigh_alpha_m_energy,
            "RayleighBetaK": self.rayleigh_beta_k_energy,
            "Modal": self.modal_damping_energy,
            "Viscous": self.viscous_energy,
            "Implex": self.implex_energy,
            "Activation": self.activation_energy,
            "Dissipated": self.dissipated_energy,
            "Error": self.error_energy,
        }
        if self.element_groups:
            for gname in self.element_groups:
                row_dict[f"{GROUP_PREFIX}{gname}"] = self.group_work[gname]
            row_dict[f"{GROUP_PREFIX}Other"] = self.other_work

        if self._fh is not None:
            line = ",".join(f"{row_dict[c]:.10e}" for c in self.columns) + "\n"
            self._fh.write(line)
            if self._step_count % self.flush_every == 0:
                self._fh.flush()

        return row_dict

    def error_percent(self) -> float:
        scale = self._max_abs_input if self._max_abs_input > 0.0 else 1.0
        return 100.0 * self.error_energy / scale

    def __call__(self, state: Any) -> int:
        """Hook signature for ``AdaptiveRunner.add_hook(on_after=tracker)``."""
        self.update(time_val=getattr(state, "time", None))
        if self.max_error_percent is not None and self._max_abs_input > 1.0e-12:
            if abs(self.error_percent()) > self.max_error_percent:
                return 1  # ask adaptive solver to cut next step size
        return 0

    def close(self) -> None:
        if self._fh is not None:
            self._fh.flush()
            self._fh.close()
            self._fh = None

    def __enter__(self) -> "EnergyBalanceTracker":
        return self

    def __exit__(self, exc_type, exc, tb) -> None:
        self.close()
