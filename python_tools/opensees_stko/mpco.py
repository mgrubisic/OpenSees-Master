"""
mpco.py
=======
Robust OpenSeesPy / OpenSeesPy-MP wrapper and pure-Python HDF5 reader for
OpenSees ``MPCORecorder``, combining:

1. **Validated recorder builder** (:class:`MPCORecorderConfig`,
   :func:`add_mpco_recorder`) modeled after ASDEA STKO's
   ``opensees/analysis_steps/Recorders/MPCORecorder.py``:
   * Full catalog of all standard OpenSees ``-N`` nodal and ``-E`` element
     result keywords (clearly distinguishing standard OpenSees keywords from
     ASDEA-only extensions).
   * Strict ASCII-only path validation (HDF5 cannot handle non-ASCII paths).
   * Automatic MPI partition filename formatting (``<base>.part-<pid>.mpco``)
     and automatic ``-sync`` support for synchronized ``MODEL_STAGE[k]``
     indexing under ``_PARALLEL_INTERPRETERS`` (see ``hpc/MPCO_PARALLEL.md``).
2. **Pure-Python HDF5 reader** (:class:`MPCOReader`, requires ``h5py`` +
   ``numpy``; zero ``PyMpc`` dependency):
   * Opens either a single ``.mpco`` file or automatically discovers and
     merges multi-partition ``<base>.part-*.mpco`` files from OpenSeesPy-MP!
   * Lists model stages, available nodal/element results, node coordinates,
     and extracts time histories with automatic MPI boundary-node reduction
     (``AVG`` for displacements/velocities/accelerations, ``SUM`` for
     reactions/forces).
"""

from __future__ import annotations

import glob
import os
import re
from dataclasses import dataclass, field
from typing import Any, Dict, Iterable, List, Optional, Sequence, Tuple, Union


# ---------------------------------------------------------------------------
# Catalog of MPCO result keywords (matched against SRC/recorder/MPCORecorder.cpp
# and ASDEA external_solvers_STKO/opensees/analysis_steps/Recorders/MPCORecorder.py)
# ---------------------------------------------------------------------------

STANDARD_NODAL_RESULTS: Tuple[str, ...] = (
    "displacement",
    "rotation",
    "velocity",
    "angularVelocity",
    "acceleration",
    "angularAcceleration",
    "reactionForce",
    "reactionMoment",
    "reactionForceIncludingInertia",
    "reactionMomentIncludingInertia",
    "rayleighForce",
    "rayleighMoment",
    "unbalancedForce",
    "unbalancedMoment",
    "unbalancedForceIncludingInertia",
    "unbalancedMomentIncludingInertia",
    "pressure",
    "modesOfVibration",
    "modesOfVibrationRotational",
)

ASDEA_ONLY_NODAL_RESULTS: Tuple[str, ...] = (
    "bondSlip",
    "bondStress",
    "bondForce",
)

ALL_NODAL_RESULTS: Tuple[str, ...] = STANDARD_NODAL_RESULTS + ASDEA_ONLY_NODAL_RESULTS

BUILTIN_ELEMENT_RESULTS: Tuple[str, ...] = (
    "force",
    "localForce",
    "deformation",
    "damage",
    "equivalentPlasticStrain",
    "cw",
    "section.force",
    "section.deformation",
    "material.stress",
    "material.strain",
    "material.damage",
    "material.equivalentPlasticStrain",
    "material.cw",
    "section.fiber.stress",
    "section.fiber.strain",
    "section.fiber.damage",
    "section.fiber.equivalentPlasticStrain",
    "section.fiber.cw",
)

# Map CLI keyword -> HDF5 group name inside MODEL_STAGE[k]/RESULTS/ON_NODES/
NODAL_RESULT_TO_H5: Dict[str, str] = {
    "displacement": "DISPLACEMENT",
    "rotation": "ROTATION",
    "velocity": "VELOCITY",
    "angularVelocity": "ANGULAR_VELOCITY",
    "acceleration": "ACCELERATION",
    "angularAcceleration": "ANGULAR_ACCELERATION",
    "reactionForce": "REACTION_FORCE",
    "reactionMoment": "REACTION_MOMENT",
    "reactionForceIncludingInertia": "REACTION_FORCE_INCLUDING_INERTIA",
    "reactionMomentIncludingInertia": "REACTION_MOMENT_INCLUDING_INERTIA",
    "rayleighForce": "RAYLEIGH_FORCE",
    "rayleighMoment": "RAYLEIGH_MOMENT",
    "unbalancedForce": "UNBALANCED_FORCE",
    "unbalancedMoment": "UNBALANCED_MOMENT",
    "unbalancedForceIncludingInertia": "UNBALANCED_FORCE_INCLUDING_INERTIA",
    "unbalancedMomentIncludingInertia": "UNBALANCED_MOMENT_INCLUDING_INERTIA",
    "pressure": "PRESSURE",
    "modesOfVibration": "MODES_OF_VIBRATION(U)",
    "modesOfVibrationRotational": "MODES_OF_VIBRATION(R)",
}

# Results that are additive across MPI partition boundaries (forces/reactions);
# all other nodal results (kinematics/pressure) are averaged across owning partitions.
_SUM_H5_NODAL_RESULTS = frozenset((
    "REACTION_FORCE",
    "REACTION_MOMENT",
    "REACTION_FORCE_INCLUDING_INERTIA",
    "REACTION_MOMENT_INCLUDING_INERTIA",
    "RAYLEIGH_FORCE",
    "RAYLEIGH_MOMENT",
    "UNBALANCED_FORCE",
    "UNBALANCED_MOMENT",
    "UNBALANCED_FORCE_INCLUDING_INERTIA",
    "UNBALANCED_MOMENT_INCLUDING_INERTIA",
))


def validate_ascii_path(path: str) -> str:
    """Validate non-empty ASCII-only file path (HDF5 rejects non-ASCII characters)."""
    cleaned = (path or "").strip()
    if not cleaned or not os.path.basename(cleaned):
        raise ValueError("MPCORecorder Error: file path cannot be empty.")
    bad = sorted({ch for ch in cleaned if ord(ch) >= 128})
    if bad:
        raise ValueError(
            f"MPCORecorder Error: HDF5 paths must be ASCII-only. "
            f"Invalid character(s) {bad} found in '{cleaned}'."
        )
    return cleaned


@dataclass
class MPCORecorderConfig:
    """Configuration for ``ops.recorder("mpco", ...)``.

    Parameters
    ----------
    filepath : str
        Base output path (with or without ``.mpco`` extension). In MPI runs
        (``ops.getNP() > 1``), automatically becomes ``<base>.part-<pid>.mpco``
        unless ``partition_suffix=False``.
    nodal_results : sequence of str
        Keywords passed after ``-N`` (see :data:`STANDARD_NODAL_RESULTS`).
    element_results : sequence of str
        Built-in or custom keywords passed after ``-E``.
    dt : float, optional
        Output sampling time interval (``-T dt <dt>``). Mutually exclusive with ``nsteps``.
    nsteps : int, optional
        Output sampling step stride (``-T nsteps <nsteps>``). Mutually exclusive with ``dt``.
    regions : sequence of int
        Optional OpenSees region tags (each passed as ``-R <tag>``).
    sync : bool
        If True and running in MPI (``np > 1``), passes ``-sync`` to synchronize
        ``MODEL_STAGE[k]`` creation across ranks (requires OpenSees-Master with
        the ``-sync`` patch; see ``hpc/MPCO_PARALLEL.md``).
    partition_suffix : bool
        If True (default) and ``np > 1``, inserts ``.part-<pid>`` before ``.mpco``.
    create_dirs : bool
        Create missing parent directories automatically (on rank 0 / locally).
    strict : bool
        Validate ``nodal_results`` against :data:`STANDARD_NODAL_RESULTS` (or
        :data:`ALL_NODAL_RESULTS` when ``allow_asdea_extensions=True``).
    allow_asdea_extensions : bool
        Allow ASDEA-only nodal keywords (``bondSlip``/``bondStress``/``bondForce``)
        and optional ``compress`` / ``full_model_stages`` flags.
    compress : str, optional
        ASDEA-only: ``None``, ``"model"``, or ``"model_and_results"``.
    full_model_stages : bool
        ASDEA-only: pass ``-fullModelStages``.
    """

    filepath: str
    nodal_results: Sequence[str] = ("displacement",)
    element_results: Sequence[str] = ()
    dt: Optional[float] = None
    nsteps: Optional[int] = None
    regions: Sequence[int] = ()
    sync: bool = True
    partition_suffix: bool = True
    create_dirs: bool = True
    strict: bool = True
    allow_asdea_extensions: bool = False
    compress: Optional[str] = None
    full_model_stages: bool = False

    def build_args(self, pid: int = 0, np: int = 1) -> Tuple[str, List[Any]]:
        """Validate configuration and return ``(resolved_filepath, ops_recorder_args)``."""
        raw_path = validate_ascii_path(self.filepath)
        base = raw_path[:-5] if raw_path.lower().endswith(".mpco") else raw_path
        if np > 1 and self.partition_suffix:
            resolved = f"{base}.part-{pid}.mpco"
        else:
            resolved = f"{base}.mpco"

        if self.dt is not None and self.nsteps is not None:
            raise ValueError("MPCORecorderConfig: 'dt' and 'nsteps' are mutually exclusive.")
        if self.dt is not None and self.dt <= 0.0:
            raise ValueError("MPCORecorderConfig: 'dt' must be > 0.")
        if self.nsteps is not None and self.nsteps <= 0:
            raise ValueError("MPCORecorderConfig: 'nsteps' must be > 0.")

        allowed_nodal = ALL_NODAL_RESULTS if self.allow_asdea_extensions else STANDARD_NODAL_RESULTS
        if self.strict:
            for item in self.nodal_results:
                if item not in allowed_nodal:
                    extra_hint = (
                        " (set allow_asdea_extensions=True if using OpenSees-ASDEA)"
                        if item in ASDEA_ONLY_NODAL_RESULTS
                        else ""
                    )
                    raise ValueError(
                        f"Unknown MPCORecorder nodal result '{item}'{extra_hint}. "
                        f"Valid: {', '.join(allowed_nodal)}"
                    )

        args: List[Any] = ["mpco", resolved]
        if self.nodal_results:
            args.append("-N")
            args.extend(str(x) for x in self.nodal_results)
        if self.dt is not None:
            args.extend(["-T", "dt", float(self.dt)])
        elif self.nsteps is not None:
            args.extend(["-T", "nsteps", int(self.nsteps)])
        if self.element_results:
            args.append("-E")
            args.extend(str(x) for x in self.element_results)
        for rtag in self.regions:
            args.extend(["-R", int(rtag)])
        if self.sync and np > 1:
            args.append("-sync")

        if self.compress is not None:
            if not self.allow_asdea_extensions:
                raise ValueError("compress requires allow_asdea_extensions=True (OpenSees-ASDEA).")
            if self.compress == "model":
                args.extend(["-compress", 1])
            elif self.compress == "model_and_results":
                args.extend(["-compress", 1, "-results"])
            else:
                raise ValueError("compress must be None, 'model', or 'model_and_results'.")
        if self.full_model_stages:
            if not self.allow_asdea_extensions:
                raise ValueError("full_model_stages requires allow_asdea_extensions=True.")
            args.append("-fullModelStages")

        return resolved, args


def add_mpco_recorder(ops: Any, config: MPCORecorderConfig) -> Tuple[int, str]:
    """Register an ``MPCORecorder`` on *ops* and return ``(recorder_tag, resolved_filepath)``."""
    try:
        np_ = max(1, int(ops.getNP()))
        pid = int(ops.getPID())
    except Exception:
        pid, np_ = 0, 1

    resolved, args = config.build_args(pid=pid, np=np_)
    parent = os.path.dirname(os.path.abspath(resolved))
    if config.create_dirs and parent:
        os.makedirs(parent, exist_ok=True)

    rec_tag = ops.recorder(*args)
    return (int(rec_tag) if rec_tag is not None else -1), resolved


# ---------------------------------------------------------------------------
# Pure-Python HDF5 Reader for single & multi-part .mpco databases
# ---------------------------------------------------------------------------

_STAGE_RE = re.compile(r"^MODEL_STAGE\[(\d+)\]$")
_STEP_RE = re.compile(r"^STEP_(\d+)$")
_PART_RE = re.compile(r"\.part-(\d+)\.mpco$", re.IGNORECASE)


def _discover_mpco_files(path_or_base: str) -> List[str]:
    """Resolve a single ``.mpco`` file or all matching ``<base>.part-*.mpco`` files."""
    if os.path.isfile(path_or_base):
        m = _PART_RE.search(path_or_base)
        if not m:
            return [path_or_base]
        # User passed one part file -> check if sibling parts exist
        base = path_or_base[: m.start()]
        parts = glob.glob(f"{base}.part-*.mpco")
    else:
        base = path_or_base[:-5] if path_or_base.lower().endswith(".mpco") else path_or_base
        single = f"{base}.mpco"
        if os.path.isfile(single):
            return [single]
        parts = glob.glob(f"{base}.part-*.mpco")

    if not parts:
        raise FileNotFoundError(f"No .mpco or .part-*.mpco files found for '{path_or_base}'")

    def _part_key(p: str) -> int:
        mm = _PART_RE.search(p)
        return int(mm.group(1)) if mm else 0

    return sorted(parts, key=_part_key)


class MPCOReader:
    """Pure-Python HDF5 reader for single or multi-partition ``.mpco`` databases.

    Requires ``h5py`` and ``numpy`` (no ``PyMpc`` / STKO installation needed).

    Example
    -------
    .. code-block:: python

        with MPCOReader("results/model.mpco") as reader:
            print("Stages:", reader.stages())
            times, disp = reader.get_nodal_history("displacement", [2, 3])
            # disp.shape == (n_steps, 2, n_components)
    """

    def __init__(self, path_or_base: str) -> None:
        try:
            import h5py
            import numpy as np
        except ImportError as exc:
            raise ImportError(
                "MPCOReader requires 'h5py' and 'numpy'. Install via: pip install h5py numpy"
            ) from exc
        self._h5py = h5py
        self._np = np
        self.files: List[str] = _discover_mpco_files(path_or_base)
        self._handles = [h5py.File(p, "r") for p in self.files]

    def close(self) -> None:
        for h in self._handles:
            try:
                h.close()
            except Exception:
                pass
        self._handles.clear()

    def __enter__(self) -> "MPCOReader":
        return self

    def __exit__(self, exc_type, exc, tb) -> None:
        self.close()

    def stages(self) -> List[int]:
        """Return sorted integer ``MODEL_STAGE[k]`` indices present across files."""
        stage_ids = set()
        for h in self._handles:
            for k in h.keys():
                m = _STAGE_RE.match(k)
                if m:
                    stage_ids.add(int(m.group(1)))
        return sorted(stage_ids)

    def _resolve_stage(self, stage: Optional[int]) -> str:
        all_stages = self.stages()
        if not all_stages:
            raise ValueError("No MODEL_STAGE[k] groups found in .mpco file(s).")
        idx = all_stages[-1] if stage is None else int(stage)
        return f"MODEL_STAGE[{idx}]"

    def nodal_results(self, stage: Optional[int] = None) -> List[str]:
        """Return sorted HDF5 nodal result group names in *stage*."""
        sg = self._resolve_stage(stage)
        names = set()
        for h in self._handles:
            p = f"{sg}/RESULTS/ON_NODES"
            if p in h:
                names.update(h[p].keys())
        return sorted(names)

    def element_results(self, stage: Optional[int] = None) -> List[str]:
        """Return sorted HDF5 element result group names in *stage*."""
        sg = self._resolve_stage(stage)
        names = set()
        for h in self._handles:
            p = f"{sg}/RESULTS/ON_ELEMENTS"
            if p in h:
                names.update(h[p].keys())
        return sorted(names)

    def nodes(self, stage: Optional[int] = None) -> Tuple[Any, Any]:
        """Return deduplicated ``(node_ids, coordinates)`` merged across partitions."""
        np = self._np
        sg = self._resolve_stage(stage)
        seen: Dict[int, Any] = {}
        for h in self._handles:
            p = f"{sg}/MODEL/NODES"
            if p not in h:
                continue
            ids = np.asarray(h[f"{p}/ID"]).reshape(-1)
            coords = np.asarray(h[f"{p}/COORDINATES"])
            for nid, xyz in zip(ids, coords):
                seen.setdefault(int(nid), xyz)
        if not seen:
            return np.array([], dtype=int), np.empty((0, 0), dtype=float)
        sorted_ids = sorted(seen.keys())
        return np.array(sorted_ids, dtype=int), np.vstack([seen[i] for i in sorted_ids])

    def _resolve_nodal_result_name(self, result_name: str) -> str:
        if result_name in NODAL_RESULT_TO_H5:
            return NODAL_RESULT_TO_H5[result_name]
        return result_name.upper()

    def get_nodal_history(
        self,
        result_name: str,
        node_tags: Union[int, Sequence[int]],
        *,
        stage: Optional[int] = None,
        component: Optional[int] = None,
        boundary_reduce: str = "auto",
    ) -> Tuple[Any, Any]:
        """Extract nodal result time history across single or multi-part ``.mpco`` files.

        Parameters
        ----------
        result_name : str
            Either an OpenSees keyword (e.g. ``"displacement"``, ``"reactionForce"``)
            or the raw HDF5 group name (e.g. ``"DISPLACEMENT"``).
        node_tags : int or sequence of int
            Node tag(s) to extract.
        stage : int, optional
            ``MODEL_STAGE`` index (defaults to the last stage).
        component : int, optional
            Optional 0-based component slice (e.g. ``0`` for X). If None, returns
            all components.
        boundary_reduce : {"auto", "avg", "sum"}
            How to combine boundary nodes that appear in multiple partition files.
            ``"auto"`` uses ``"sum"`` for reaction/rayleigh/unbalanced forces and
            ``"avg"`` for displacements/velocities/accelerations/pressures.

        Returns
        -------
        times : numpy.ndarray, shape ``(n_steps,)``
        values : numpy.ndarray
            Shape ``(n_steps, n_nodes, n_comp)`` (or squeezed if ``node_tags`` is
            a scalar int and/or ``component`` is given).
        """
        np = self._np
        sg = self._resolve_stage(stage)
        h5_name = self._resolve_nodal_result_name(result_name)
        scalar_node = isinstance(node_tags, (int, np.integer))
        tags = [int(node_tags)] if scalar_node else [int(t) for t in node_tags]

        if boundary_reduce == "auto":
            op = "sum" if h5_name in _SUM_H5_NODAL_RESULTS else "avg"
        elif boundary_reduce in ("avg", "sum"):
            op = boundary_reduce
        else:
            raise ValueError("boundary_reduce must be 'auto', 'avg', or 'sum'")

        # Collect sorted step IDs & times across partitions
        step_times: Dict[int, float] = {}
        part_index: List[Tuple[Any, Dict[int, int], int]] = []  # (data_group, {node_id: row}, ncomp)
        ncomp = None

        for h in self._handles:
            rpath = f"{sg}/RESULTS/ON_NODES/{h5_name}"
            if rpath not in h:
                continue
            rgrp = h[rpath]
            ids = np.asarray(rgrp["ID"]).reshape(-1)
            row_map = {int(nid): idx for idx, nid in enumerate(ids)}
            dgrp = rgrp["DATA"]
            for sname in dgrp.keys():
                m = _STEP_RE.match(sname)
                if not m:
                    continue
                sid = int(m.group(1))
                dset = dgrp[sname]
                if ncomp is None:
                    ncomp = dset.shape[1] if dset.ndim > 1 else 1
                if sid not in step_times:
                    t_attr = dset.attrs.get("TIME", float(sid))
                    step_times[sid] = float(np.asarray(t_attr).reshape(-1)[0])
            part_index.append((dgrp, row_map, ncomp or 1))

        if not step_times or ncomp is None:
            raise KeyError(f"No data found for nodal result '{h5_name}' in {sg}")

        sorted_steps = sorted(step_times.keys())
        times = np.array([step_times[s] for s in sorted_steps], dtype=float)
        acc = np.zeros((len(sorted_steps), len(tags), ncomp), dtype=float)
        cnt = np.zeros((len(sorted_steps), len(tags), 1), dtype=float)

        for dgrp, row_map, _ in part_index:
            local_pairs = [(j, row_map[t]) for j, t in enumerate(tags) if t in row_map]
            if not local_pairs:
                continue
            out_cols = [p[0] for p in local_pairs]
            src_rows = [p[1] for p in local_pairs]
            for ti, sid in enumerate(sorted_steps):
                sname = f"STEP_{sid}"
                if sname not in dgrp:
                    continue
                arr = np.asarray(dgrp[sname], dtype=float)
                if arr.ndim == 1:
                    arr = arr[:, None]
                acc[ti, out_cols, :] += arr[src_rows, :]
                cnt[ti, out_cols, 0] += 1.0

        if op == "avg":
            mask = cnt > 0.0
            acc = np.where(mask, acc / np.where(mask, cnt, 1.0), np.nan)
        else:
            acc = np.where(cnt > 0.0, acc, np.nan)

        if component is not None:
            acc = acc[:, :, int(component)]
        if scalar_node:
            acc = acc[:, 0]
        return times, acc
