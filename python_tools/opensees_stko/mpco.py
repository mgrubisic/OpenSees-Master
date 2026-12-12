"""
mpco.py
=======
Robust OpenSeesPy / OpenSeesPy-MP wrapper and high-performance pure-Python
HDF5 reader & engineering post-processor for OpenSees ``MPCORecorder``.

Combines:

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

2. **Level-1 High-Performance HDF5 Reader** (:class:`MPCOReader`, requires
   ``h5py`` + ``numpy``; zero ``PyMpc`` dependency):

   * Opens either a single ``.mpco`` file or automatically discovers and
     merges multi-partition ``<base>.part-*.mpco`` files from OpenSeesPy-MP.
   * **Zero-copy ``mmap`` + ``H5Dget_offset`` fast path**: standard OpenSees
     ``MPCORecorder`` writes every ``STEP_i`` as a contiguous, uncompressed
     ``H5T_IEEE_F64LE`` dataset. ``MPCOReader`` reads ONLY the requested
     node/element rows directly from memory-mapped OS pages (bypassing
     ``libhdf5`` copy overhead), with automatic sorted-hyperslab fallback for
     compressed/chunked ASDEA ``.mpco`` files.
   * **Step-metadata caching** per ``(file, stage, result)`` plus optional
     time-window (``t_min`` / ``t_max``) and ``stride`` decimation.
   * **Multi-process parallel reading** (``workers > 1`` or ``workers="auto"``)
     via ``ProcessPoolExecutor`` so each MPI partition file is read on its own
     core without Python GIL or ``libhdf5`` global-lock contention.
   * Full support for **nodal results** (with automatic MPI boundary reduction:
     ``AVG`` for kinematics, ``SUM`` for reactions/forces) AND **element
     results** (``force``, ``localForce``, ``deformation``, ``section.force``,
     ``material.stress``, etc.).

3. **Vectorized Structural Engineering Post-Processing**:

   * :func:`compute_interstory_drift` — vectorized multi-story IDR time
     histories, peak drifts, peak times, and residual drifts.
   * :func:`compute_hysteretic_energy` — vectorized trapezoidal cumulative &
     total hysteretic energy :math:`\\int F\\,du` for 1D/2D/3D arrays.
   * :func:`compute_envelopes` — vectorized ``max``, ``min``, ``abs_max``,
     ``t_at_abs_max``, and ``residual`` envelopes with NaN auditing.
   * :func:`compute_base_shear` — total base shear time history across base
     support nodes (with MPI boundary ``SUM`` reduction).

For **Level-2 multi-record IDA/MSA Parquet ETL & Polars (Rust) analytics**,
see :mod:`opensees_stko.mpco_polars`.
"""

from __future__ import annotations

import concurrent.futures
import glob
import mmap
import multiprocessing
import os
import re
import sys
from dataclasses import dataclass
from typing import Any, Dict, List, Optional, Sequence, Tuple, Union

# Optional Level-3 Rust (PyO3 + memmap2 + rayon) backend
try:
    import mpco_fast as _mpco_fast

    HAS_RUST_BACKEND: bool = True
except ImportError:
    _mpco_fast = None
    HAS_RUST_BACKEND = False


def mpco_fast_info() -> Dict[str, Any]:
    """Return status and thread count of the optional Level-3 Rust ``mpco_fast`` backend."""
    if not HAS_RUST_BACKEND or _mpco_fast is None:
        return {"available": False, "version": None, "rayon_threads": 0}
    return {
        "available": True,
        "version": getattr(_mpco_fast, "__version__", "unknown"),
        "rayon_threads": int(_mpco_fast.num_threads()),
    }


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
# Internal helpers: file discovery, step metadata indexing, mmap & workers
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


def _resolve_nodal_result_name(result_name: str) -> str:
    if result_name in NODAL_RESULT_TO_H5:
        return NODAL_RESULT_TO_H5[result_name]
    return result_name.upper()


def _resolve_workers(workers: Union[int, str], n_items: int) -> int:
    if isinstance(workers, str):
        if workers.lower() != "auto":
            raise ValueError(f"workers must be an int >= 1 or 'auto', got {workers!r}")
        w = min(max(1, n_items), os.cpu_count() or 1)
    else:
        w = int(workers)
        if w < 1:
            raise ValueError(f"workers must be >= 1, got {workers!r}")
        w = min(w, max(1, n_items))
    return w


@dataclass
class _DatasetGroupIndex:
    """Cached metadata for a single HDF5 result group (``ID`` + ``DATA/STEP_*``)."""

    ids: Any  # 1D int64 ndarray
    row_map: Dict[int, int]  # tag -> row index
    step_ids: Any  # sorted 1D int64 ndarray
    step_names: Tuple[str, ...]
    times: Any  # 1D float64 ndarray aligned with step_ids
    offsets: Any  # 1D int64 ndarray (-1 when dataset is not mmap-eligible)
    shapes: Tuple[Tuple[int, int], ...]  # (n_rows, n_comp) per step
    dtype: Any  # numpy dtype
    ncomp: int


def _scan_dataset_group(
    rgrp: Any,
    np: Any,
    mm_len: int = 0,
    read_times: bool = True,
) -> _DatasetGroupIndex:
    """Scan ``ID`` and ``DATA/STEP_*`` datasets once via low-level ``h5py.h5d``/``h5a``.

    Using ``h5py.h5d.open`` + ``did.get_offset()`` avoids constructing thousands
    of Python ``h5py.Dataset`` and ``AttributeManager`` wrappers. In HDF5,
    ``H5Dget_offset`` returns ``None`` for any chunked/compressed dataset, so
    ``off >= 0`` directly guarantees contiguous, uncompressed storage.
    """
    import h5py

    ids = np.asarray(rgrp["ID"], dtype=np.int64).reshape(-1)
    row_map = {int(nid): idx for idx, nid in enumerate(ids.tolist())}
    dgrp = rgrp["DATA"]
    dgrp_id = dgrp.id

    entries: List[Tuple[int, str]] = []
    for sname in dgrp.keys():
        m = _STEP_RE.match(sname)
        if m:
            entries.append((int(m.group(1)), sname))
    entries.sort(key=lambda x: x[0])

    n_steps = len(entries)
    step_ids = np.empty(n_steps, dtype=np.int64)
    times = np.empty(n_steps, dtype=np.float64)
    offsets = np.full(n_steps, -1, dtype=np.int64)
    step_names: List[str] = []
    shapes: List[Tuple[int, int]] = []
    dtype = np.dtype(np.float64)
    ncomp = 1
    first_float_eligible = False

    h5d_open = h5py.h5d.open
    h5a_open = h5py.h5a.open
    h5a_exists = h5py.h5a.exists
    t_buf = np.empty((1,), dtype=np.float64)

    for i, (sid, sname) in enumerate(entries):
        step_ids[i] = sid
        step_names.append(sname)
        sname_b = sname.encode("ascii")
        did = h5d_open(dgrp_id, sname_b)
        try:
            if read_times:
                if h5a_exists(did, b"TIME"):
                    aid = h5a_open(did, b"TIME")
                    try:
                        # Fast path for scalar/1-element float64 TIME attribute
                        if aid.get_space().get_simple_extent_npoints() == 1:
                            aid.read(t_buf)
                            times[i] = float(t_buf[0])
                        else:
                            arr_t = np.empty(aid.shape, dtype=aid.dtype)
                            aid.read(arr_t)
                            times[i] = float(arr_t.reshape(-1)[0])
                    finally:
                        aid.close()
                else:
                    times[i] = float(sid)
            else:
                times[i] = float(sid)

            dims = did.get_space().get_simple_extent_dims()
            if len(dims) == 1:
                nr, nc = int(dims[0]), 1
            else:
                nr, nc = int(dims[0]), int(dims[1])
            shapes.append((nr, nc))

            if i == 0:
                ncomp = nc
                dtype = np.dtype(did.dtype)
                first_float_eligible = (dtype.kind == "f" and dtype.itemsize in (4, 8))

            # H5Dget_offset returns None for chunked/compressed datasets
            if mm_len > 0 and first_float_eligible:
                off = did.get_offset()
                if off is not None and off >= 0:
                    nbytes = nr * nc * dtype.itemsize
                    if off + nbytes <= mm_len:
                        offsets[i] = int(off)
        finally:
            did.close()

    return _DatasetGroupIndex(
        ids=ids,
        row_map=row_map,
        step_ids=step_ids,
        step_names=tuple(step_names),
        times=times,
        offsets=offsets,
        shapes=tuple(shapes),
        dtype=dtype,
        ncomp=ncomp,
    )


def _select_step_indices(
    times: Any,
    np: Any,
    t_min: Optional[float],
    t_max: Optional[float],
    stride: int,
) -> Any:
    """Return 1D int64 index array into ``times`` matching window & stride."""
    if stride < 1:
        raise ValueError(f"stride must be >= 1, got {stride}")
    mask = np.ones(len(times), dtype=bool)
    if t_min is not None:
        mask &= times >= float(t_min)
    if t_max is not None:
        mask &= times <= float(t_max)
    idx = np.nonzero(mask)[0]
    if stride > 1:
        idx = idx[::stride]
    return idx


def _read_rows_from_group(
    dgrp: Any,
    idx: _DatasetGroupIndex,
    step_positions: Any,
    src_rows: Any,
    mm: Optional[mmap.mmap],
    np: Any,
    use_mmap: bool = True,
) -> Any:
    """Read ``(len(step_positions), len(src_rows), idx.ncomp)`` float64 array.

    Uses zero-copy ``mmap`` strided views when offsets are available; falls back
    to sorted-unique HDF5 row selection for compressed/chunked datasets.
    """
    n_out_steps = len(step_positions)
    n_sel = len(src_rows)
    out = np.empty((n_out_steps, n_sel, idx.ncomp), dtype=np.float64)
    if n_out_steps == 0 or n_sel == 0:
        return out

    src_rows_arr = np.asarray(src_rows, dtype=np.intp)
    # Precompute unique-sorted mapping for HDF5 hyperslab fallback
    uniq_rows: Optional[List[int]] = None
    inv_rows: Optional[Any] = None

    offsets = idx.offsets
    shapes = idx.shapes
    step_names = idx.step_names
    dtype = idx.dtype
    can_mmap = use_mmap and (mm is not None)

    for oi, pos in enumerate(step_positions.tolist()):
        off = int(offsets[pos])
        nr, nc = shapes[pos]
        if can_mmap and off >= 0:
            # Zero-copy 2D view directly over OS page cache; touches only requested pages
            view = np.ndarray(shape=(nr, nc), dtype=dtype, buffer=mm, offset=off)
            out[oi, :, :] = view[src_rows_arr, :]
        else:
            # Sorted-unique HDF5 fancy indexing (h5py requires strictly increasing indices)
            if uniq_rows is None:
                u, inv = np.unique(src_rows_arr, return_inverse=True)
                uniq_rows = u.tolist()
                inv_rows = inv
            dset = dgrp[step_names[pos]]
            sub = np.asarray(dset[uniq_rows], dtype=np.float64)
            if sub.ndim == 1:
                sub = sub[:, None]
            out[oi, :, :] = sub[inv_rows, :]

    return out


def _read_partition_nodal_worker(
    args: Tuple[str, str, str, Optional[List[int]], Optional[float], Optional[float], int, bool],
) -> Optional[Tuple[Any, Any, List[int], Any, int]]:
    """Top-level picklable worker for parallel multi-partition nodal reads."""
    file_path, stage_name, h5_name, tags, t_min, t_max, stride, use_mmap = args
    import h5py
    import numpy as np

    rpath = f"{stage_name}/RESULTS/ON_NODES/{h5_name}"
    mm_fh = None
    mm_obj = None
    try:
        with h5py.File(file_path, "r") as h:
            if rpath not in h:
                return None
            if use_mmap and os.path.getsize(file_path) > 0:
                mm_fh = open(file_path, "rb")
                mm_obj = mmap.mmap(mm_fh.fileno(), 0, access=mmap.ACCESS_READ)
            mm_len = len(mm_obj) if mm_obj is not None else 0
            rgrp = h[rpath]
            idx = _scan_dataset_group(rgrp, np, mm_len=mm_len)
            if len(idx.step_ids) == 0:
                return None

            if tags is None:
                local_tags = idx.ids.tolist()
                out_cols = local_tags  # caller maps tag -> col
                src_rows = list(range(len(local_tags)))
            else:
                local_pairs = [(j, idx.row_map[t]) for j, t in enumerate(tags) if t in idx.row_map]
                if not local_pairs:
                    # Still return step metadata (empty values) so time axis is complete
                    pos = _select_step_indices(idx.times, np, t_min, t_max, stride)
                    return (
                        idx.step_ids[pos],
                        idx.times[pos],
                        [],
                        np.empty((len(pos), 0, idx.ncomp), dtype=np.float64),
                        idx.ncomp,
                    )
                out_cols = [p[0] for p in local_pairs]
                src_rows = [p[1] for p in local_pairs]

            pos = _select_step_indices(idx.times, np, t_min, t_max, stride)
            vals = _read_rows_from_group(rgrp["DATA"], idx, pos, src_rows, mm_obj, np, use_mmap=use_mmap)
            return idx.step_ids[pos], idx.times[pos], out_cols, vals, idx.ncomp
    finally:
        if mm_obj is not None:
            try:
                mm_obj.close()
            except Exception:
                pass
        if mm_fh is not None:
            try:
                mm_fh.close()
            except Exception:
                pass


def _read_partition_element_worker(
    args: Tuple[
        str,
        str,
        str,
        Optional[str],
        Optional[List[int]],
        Optional[float],
        Optional[float],
        int,
        bool,
    ],
) -> List[Tuple[str, Any, Any, List[int], Any, int]]:
    """Top-level picklable worker for parallel multi-partition element reads."""
    file_path, stage_name, result_name, header, tags, t_min, t_max, stride, use_mmap = args
    import h5py
    import numpy as np

    rpath = f"{stage_name}/RESULTS/ON_ELEMENTS/{result_name}"
    results: List[Tuple[str, Any, Any, List[int], Any, int]] = []
    mm_fh = None
    mm_obj = None
    try:
        with h5py.File(file_path, "r") as h:
            if rpath not in h:
                return results
            if use_mmap and os.path.getsize(file_path) > 0:
                mm_fh = open(file_path, "rb")
                mm_obj = mmap.mmap(mm_fh.fileno(), 0, access=mmap.ACCESS_READ)
            mm_len = len(mm_obj) if mm_obj is not None else 0
            parent = h[rpath]
            hnames = [header] if header is not None else sorted(parent.keys())
            for hname in hnames:
                if hname not in parent:
                    continue
                hgrp = parent[hname]
                if "ID" not in hgrp or "DATA" not in hgrp:
                    continue
                idx = _scan_dataset_group(hgrp, np, mm_len=mm_len)
                if len(idx.step_ids) == 0:
                    continue
                pos = _select_step_indices(idx.times, np, t_min, t_max, stride)
                if tags is None:
                    out_cols = idx.ids.tolist()
                    src_rows = list(range(len(out_cols)))
                else:
                    local_pairs = [(j, idx.row_map[t]) for j, t in enumerate(tags) if t in idx.row_map]
                    if not local_pairs:
                        continue
                    out_cols = [p[0] for p in local_pairs]
                    src_rows = [p[1] for p in local_pairs]
                vals = _read_rows_from_group(
                    hgrp["DATA"], idx, pos, src_rows, mm_obj, np, use_mmap=use_mmap
                )
                results.append((hname, idx.step_ids[pos], idx.times[pos], out_cols, vals, idx.ncomp))
    finally:
        if mm_obj is not None:
            try:
                mm_obj.close()
            except Exception:
                pass
        if mm_fh is not None:
            try:
                mm_fh.close()
            except Exception:
                pass
    return results


# ---------------------------------------------------------------------------
# High-Performance HDF5 Reader for single & multi-part .mpco databases
# ---------------------------------------------------------------------------

class MPCOReader:
    """High-performance pure-Python HDF5 reader for single or multi-partition ``.mpco`` files.

    Requires ``h5py`` and ``numpy`` (no ``PyMpc`` / STKO installation needed).

    Performance architecture (Level 1)
    ----------------------------------
    * **Zero-copy ``mmap`` row-selective reads**: Standard OpenSees ``MPCORecorder``
      stores every ``STEP_i`` as a contiguous, uncompressed ``float64`` dataset
      (``H5T_IEEE_F64LE``). ``MPCOReader`` caches dataset byte offsets via
      ``H5Dget_offset`` and slices *only* the requested node/element rows directly
      from memory-mapped OS pages (10x-100x faster than full-array ``h5py`` reads
      on large meshes). Compressed/chunked ASDEA files automatically fall back to
      sorted-unique HDF5 row selection.
    * **Multi-process partition parallelism**: Pass ``workers="auto"`` or
      ``workers=N`` to read MPI ``.part-*.mpco`` files concurrently across CPU
      cores without Python GIL or ``libhdf5`` global-lock contention.

    Parameters
    ----------
    path_or_base : str
        Path to a single ``.mpco`` file, one ``.part-k.mpco`` file, or the base
        path (e.g. ``"results/model"`` or ``"results/model.mpco"``).
    use_mmap : bool
        Enable zero-copy ``mmap`` fast path (default: ``True``).

    Example
    -------
    .. code-block:: python

        with MPCOReader("results/model.mpco") as reader:
            print("Stages:", reader.stages())
            times, disp = reader.get_nodal_history(
                "displacement", [10, 20, 30], component=0, workers="auto"
            )
    """

    def __init__(
        self,
        path_or_base: str,
        *,
        use_mmap: bool = True,
        backend: str = "auto",
    ) -> None:
        try:
            import h5py
            import numpy as np
        except ImportError as exc:
            raise ImportError(
                "MPCOReader requires 'h5py' and 'numpy'. Install via: pip install h5py numpy"
            ) from exc
        if backend not in ("auto", "rust", "python"):
            raise ValueError(f"backend must be 'auto', 'rust', or 'python', got {backend!r}")
        if backend == "rust" and not HAS_RUST_BACKEND:
            raise ImportError(
                "backend='rust' requested, but 'mpco_fast' is not installed. "
                "Build via: pip install --no-build-isolation python_tools/mpco_fast"
            )
        self._h5py = h5py
        self._np = np
        self.use_mmap: bool = bool(use_mmap)
        self.backend: str = backend
        self.files: List[str] = _discover_mpco_files(path_or_base)
        self._handles = [h5py.File(p, "r") for p in self.files]
        self._mm_fhs: List[Optional[Any]] = []
        self._mmaps: List[Optional[mmap.mmap]] = []
        self._rust_mmaps: List[Optional[Any]] = []
        self._index_cache: Dict[Tuple[int, str], _DatasetGroupIndex] = {}

        for p in self.files:
            if self.use_mmap and os.path.getsize(p) > 0:
                fh = open(p, "rb")
                try:
                    mm = mmap.mmap(fh.fileno(), 0, access=mmap.ACCESS_READ)
                except Exception:
                    fh.close()
                    self._mm_fhs.append(None)
                    self._mmaps.append(None)
                else:
                    self._mm_fhs.append(fh)
                    self._mmaps.append(mm)
                if HAS_RUST_BACKEND and _mpco_fast is not None and self.backend in ("auto", "rust"):
                    try:
                        self._rust_mmaps.append(_mpco_fast.MappedFile(p))
                    except Exception:
                        self._rust_mmaps.append(None)
                else:
                    self._rust_mmaps.append(None)
            else:
                self._mm_fhs.append(None)
                self._mmaps.append(None)
                self._rust_mmaps.append(None)

    def close(self) -> None:
        for rmm in self._rust_mmaps:
            if rmm is not None:
                try:
                    rmm.close()
                except Exception:
                    pass
        self._rust_mmaps.clear()
        for mm in self._mmaps:
            if mm is not None:
                try:
                    mm.close()
                except Exception:
                    pass
        self._mmaps.clear()
        for fh in self._mm_fhs:
            if fh is not None:
                try:
                    fh.close()
                except Exception:
                    pass
        self._mm_fhs.clear()
        for h in self._handles:
            try:
                h.close()
            except Exception:
                pass
        self._handles.clear()
        self._index_cache.clear()

    def __enter__(self) -> "MPCOReader":
        return self

    def __exit__(self, exc_type, exc, tb) -> None:
        self.close()

    def _get_group_index(self, part_idx: int, rpath: str) -> Optional[_DatasetGroupIndex]:
        key = (part_idx, rpath)
        if key in self._index_cache:
            return self._index_cache[key]
        h = self._handles[part_idx]
        if rpath not in h:
            return None
        rgrp = h[rpath]
        if "ID" not in rgrp or "DATA" not in rgrp:
            return None
        mm = self._mmaps[part_idx]
        mm_len = len(mm) if mm is not None else 0
        idx = _scan_dataset_group(rgrp, self._np, mm_len=mm_len)
        self._index_cache[key] = idx
        return idx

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

    def element_headers(
        self,
        result_name: str,
        stage: Optional[int] = None,
    ) -> Dict[str, Dict[str, Any]]:
        """Inspect element-type subgroups under ``RESULTS/ON_ELEMENTS/<result_name>``.

        Returns a dict keyed by header subgroup name (e.g. ``"200-zeroLength[0:0]"``)
        containing ``num_columns``, ``components`` (raw metadata string), and
        ``element_ids`` (sorted unique element tags across all partitions).
        """
        np = self._np
        sg = self._resolve_stage(stage)
        base = f"{sg}/RESULTS/ON_ELEMENTS/{result_name}"
        info: Dict[str, Dict[str, Any]] = {}
        for h in self._handles:
            if base not in h:
                continue
            parent = h[base]
            for hname in sorted(parent.keys()):
                hgrp = parent[hname]
                if "ID" not in hgrp:
                    continue
                eids = np.asarray(hgrp["ID"], dtype=np.int64).reshape(-1).tolist()
                entry = info.setdefault(
                    hname,
                    {"num_columns": None, "components": "", "element_ids": set()},
                )
                entry["element_ids"].update(eids)
                if entry["num_columns"] is None and "NUM_COLUMNS" in hgrp.attrs:
                    entry["num_columns"] = int(np.asarray(hgrp.attrs["NUM_COLUMNS"]).reshape(-1)[0])
                if not entry["components"] and "META" in hgrp and "COMPONENTS" in hgrp["META"]:
                    raw = hgrp["META"]["COMPONENTS"][()]
                    if isinstance(raw, bytes):
                        raw = raw.decode("utf-8", errors="replace")
                    elif isinstance(raw, np.ndarray):
                        raw = raw.item()
                        if isinstance(raw, bytes):
                            raw = raw.decode("utf-8", errors="replace")
                    entry["components"] = str(raw)
        for entry in info.values():
            entry["element_ids"] = sorted(entry["element_ids"])
        return info

    def nodes(self, stage: Optional[int] = None) -> Tuple[Any, Any]:
        """Return deduplicated ``(node_ids, coordinates)`` merged across partitions."""
        np = self._np
        sg = self._resolve_stage(stage)
        id_chunks = []
        coord_chunks = []
        for h in self._handles:
            p = f"{sg}/MODEL/NODES"
            if p not in h:
                continue
            id_chunks.append(np.asarray(h[f"{p}/ID"], dtype=np.int64).reshape(-1))
            coord_chunks.append(np.asarray(h[f"{p}/COORDINATES"], dtype=np.float64))
        if not id_chunks:
            return np.array([], dtype=np.int64), np.empty((0, 0), dtype=np.float64)
        all_ids = np.concatenate(id_chunks)
        all_coords = np.vstack(coord_chunks)
        uniq_ids, first_idx = np.unique(all_ids, return_index=True)
        return uniq_ids, all_coords[first_idx]

    def _resolve_nodal_result_name(self, result_name: str) -> str:
        return _resolve_nodal_result_name(result_name)

    def _should_try_rust(self, eff_mmap: bool, backend: Optional[str]) -> bool:
        b = self.backend if backend is None else backend
        if b not in ("auto", "rust", "python"):
            raise ValueError(f"backend must be 'auto', 'rust', or 'python', got {b!r}")
        if b == "rust" and not HAS_RUST_BACKEND:
            raise ImportError(
                "backend='rust' requested, but 'mpco_fast' is not installed. "
                "Build via: pip install --no-build-isolation python_tools/mpco_fast"
            )
        return eff_mmap and HAS_RUST_BACKEND and (_mpco_fast is not None) and (b in ("auto", "rust"))

    def _rust_file_arg(self, part_idx: int) -> Any:
        if part_idx < len(self._rust_mmaps) and self._rust_mmaps[part_idx] is not None:
            return self._rust_mmaps[part_idx]
        return self.files[part_idx]

    def _prepare_rust_multipart_plan(
        self,
        entries: List[Tuple[Any, _DatasetGroupIndex, Any, List[int], List[int]]],
    ) -> Optional[Tuple[Any, Any, Dict[str, Any]]]:
        """Validate & assemble arguments for ``mpco_fast.*_multipart`` if all parts are mmap-eligible.

        *entries* is a list of ``(file_or_mmap, idx, step_positions, src_rows, out_cols)``.
        Returns ``(sorted_steps, times, rust_kwargs)`` or ``None`` if any selected step
        is compressed/chunked or non-little-endian (triggering seamless Python fallback).
        """
        np = self._np
        if not entries:
            return None

        # Validate dtype endianness & contiguous byte offsets for all selected steps
        first_dtype = entries[0][1].dtype
        if first_dtype.kind != "f" or first_dtype.itemsize not in (4, 8):
            return None
        if first_dtype.byteorder == ">" or (first_dtype.byteorder == "=" and sys.byteorder != "little"):
            return None
        is_f32 = first_dtype.itemsize == 4
        ncomp = entries[0][1].ncomp

        # Fast-path: check whether all partitions share identical step_ids (true in 99% of runs)
        ref_idx0, ref_pos0 = entries[0][1], entries[0][2]
        ref_sids = ref_idx0.step_ids[ref_pos0]
        all_aligned = True
        for _, idx, pos, src_rows, _ in entries:
            if idx.ncomp != ncomp or idx.dtype != first_dtype:
                return None
            if len(pos) > 0 and src_rows:
                if np.any(idx.offsets[pos] < 0):
                    return None
            if all_aligned and not np.array_equal(idx.step_ids[pos], ref_sids):
                all_aligned = False

        if all_aligned:
            sorted_steps = ref_sids
            times = ref_idx0.times[ref_pos0]
            arange_steps = np.arange(len(sorted_steps), dtype=np.int64)
            step_to_gs = None
        else:
            step_time_map: Dict[int, float] = {}
            for _, idx, pos, _, _ in entries:
                for p_i in pos.tolist():
                    sid = int(idx.step_ids[p_i])
                    if sid not in step_time_map:
                        step_time_map[sid] = float(idx.times[p_i])
            sorted_steps = np.array(sorted(step_time_map.keys()), dtype=np.int64)
            times = np.array([step_time_map[int(s)] for s in sorted_steps.tolist()], dtype=np.float64)
            step_to_gs = {int(s): i for i, s in enumerate(sorted_steps.tolist())}
            arange_steps = None

        file_handles: List[Any] = []
        offsets_list: List[Any] = []
        n_rows_list: List[Any] = []
        src_rows_list: List[Any] = []
        out_cols_list: List[Any] = []
        step_maps_list: List[Any] = []

        for fhandle, idx, pos, src_rows, out_cols in entries:
            if not src_rows or len(pos) == 0:
                continue
            file_handles.append(fhandle)
            offsets_list.append(np.ascontiguousarray(idx.offsets[pos], dtype=np.int64))
            n_rows_arr = np.array([idx.shapes[p_i][0] for p_i in pos.tolist()], dtype=np.int64)
            n_rows_list.append(n_rows_arr)
            src_rows_list.append(np.asarray(src_rows, dtype=np.int64))
            out_cols_list.append(np.asarray(out_cols, dtype=np.int64))
            if all_aligned:
                step_maps_list.append(arange_steps)
            else:
                step_maps_list.append(
                    np.array([step_to_gs[int(idx.step_ids[p_i])] for p_i in pos.tolist()], dtype=np.int64)
                )

        kwargs = {
            "file_paths": file_handles,
            "offsets_list": offsets_list,
            "n_rows_list": n_rows_list,
            "n_comp": ncomp,
            "src_rows_list": src_rows_list,
            "out_cols_list": out_cols_list,
            "step_row_maps_list": step_maps_list,
            "n_total_steps": len(sorted_steps),
            "is_f32": is_f32,
        }
        return sorted_steps, times, kwargs

    def get_nodal_history(
        self,
        result_name: str,
        node_tags: Optional[Union[int, Sequence[int]]] = None,
        *,
        stage: Optional[int] = None,
        component: Optional[int] = None,
        boundary_reduce: str = "auto",
        t_min: Optional[float] = None,
        t_max: Optional[float] = None,
        stride: int = 1,
        workers: Union[int, str] = 1,
        use_mmap: Optional[bool] = None,
        backend: Optional[str] = None,
        return_steps: bool = False,
    ) -> Union[Tuple[Any, Any], Tuple[Any, Any, Any]]:
        """Extract nodal result time history across single or multi-part ``.mpco`` files.

        Parameters
        ----------
        result_name : str
            Either an OpenSees keyword (e.g. ``"displacement"``, ``"reactionForce"``)
            or the raw HDF5 group name (e.g. ``"DISPLACEMENT"``).
        node_tags : int, sequence of int, or None
            Node tag(s) to extract. If ``None``, extracts all nodes sorted by tag.
        stage : int, optional
            ``MODEL_STAGE`` index (defaults to the last stage).
        component : int, optional
            Optional 0-based component slice (e.g. ``0`` for X).
        boundary_reduce : {"auto", "avg", "sum"}
            How to combine boundary nodes shared across MPI partition files.
            ``"auto"`` uses ``"sum"`` for reaction/rayleigh/unbalanced forces and
            ``"avg"`` for displacements/velocities/accelerations/pressures.
        t_min, t_max : float, optional
            Optional inclusive time window filter.
        stride : int
            Keep every *stride*-th step (default ``1``).
        workers : int or "auto"
            Number of parallel worker processes for multi-partition ``.mpco``
            databases (default ``1``). Use ``"auto"`` on HPC nodes with multiple
            ``.part-*.mpco`` files.
        use_mmap : bool, optional
            Override reader-level ``use_mmap`` setting.
        return_steps : bool
            If ``True``, returns ``(step_ids, times, values)`` instead of
            ``(times, values)``.

        Returns
        -------
        times : numpy.ndarray, shape ``(n_steps,)``
        values : numpy.ndarray
            Shape ``(n_steps, n_nodes, n_comp)`` (or squeezed if ``node_tags`` is
            a scalar int and/or ``component`` is given).
        """
        np = self._np
        sg = self._resolve_stage(stage)
        h5_name = _resolve_nodal_result_name(result_name)
        eff_mmap = self.use_mmap if use_mmap is None else bool(use_mmap)

        if node_tags is None:
            all_ids, _ = self.nodes(stage=stage)
            scalar_node = False
            tags = [int(t) for t in all_ids.tolist()]
        else:
            scalar_node = isinstance(node_tags, (int, np.integer))
            tags = [int(node_tags)] if scalar_node else [int(t) for t in node_tags]

        if boundary_reduce == "auto":
            op = "sum" if h5_name in _SUM_H5_NODAL_RESULTS else "avg"
        elif boundary_reduce in ("avg", "sum"):
            op = boundary_reduce
        else:
            raise ValueError("boundary_reduce must be 'auto', 'avg', or 'sum'")

        # Level-3 Rust (PyO3 + memmap2 + rayon) fast path across ALL partitions in one call
        if self._should_try_rust(eff_mmap, backend):
            rpath = f"{sg}/RESULTS/ON_NODES/{h5_name}"
            rust_entries: List[Tuple[str, _DatasetGroupIndex, Any, List[int], List[int]]] = []
            for pi in range(len(self._handles)):
                idx = self._get_group_index(pi, rpath)
                if idx is None or len(idx.step_ids) == 0:
                    continue
                pos = _select_step_indices(idx.times, np, t_min, t_max, stride)
                local_pairs = [(j, idx.row_map[t]) for j, t in enumerate(tags) if t in idx.row_map]
                out_cols = [p[0] for p in local_pairs]
                src_rows = [p[1] for p in local_pairs]
                rust_entries.append((self._rust_file_arg(pi), idx, pos, src_rows, out_cols))

            if not rust_entries:
                raise KeyError(f"No data found for nodal result '{h5_name}' in {sg}")

            plan = self._prepare_rust_multipart_plan(rust_entries)
            if plan is not None:
                sorted_steps, times, rkw = plan
                acc = _mpco_fast.read_multipart_mmap(
                    rkw["file_paths"],
                    rkw["offsets_list"],
                    rkw["n_rows_list"],
                    rkw["n_comp"],
                    rkw["src_rows_list"],
                    rkw["out_cols_list"],
                    rkw["step_row_maps_list"],
                    rkw["n_total_steps"],
                    len(tags),
                    reduce_op=op,
                    is_f32=rkw["is_f32"],
                )
                if component is not None:
                    acc = acc[:, :, int(component)]
                if scalar_node:
                    acc = acc[:, 0]
                if return_steps:
                    return sorted_steps, times, acc
                return times, acc

        n_workers = _resolve_workers(workers, len(self.files))
        part_results: List[Tuple[Any, Any, List[int], Any, int]] = []

        if n_workers > 1 and len(self.files) > 1:
            tasks = [
                (p, sg, h5_name, tags, t_min, t_max, stride, eff_mmap)
                for p in self.files
            ]
            with concurrent.futures.ProcessPoolExecutor(
                max_workers=n_workers,
                mp_context=multiprocessing.get_context("spawn"),
            ) as ex:
                for res in ex.map(_read_partition_nodal_worker, tasks):
                    if res is not None:
                        part_results.append(res)
        else:
            rpath = f"{sg}/RESULTS/ON_NODES/{h5_name}"
            for pi, h in enumerate(self._handles):
                idx = self._get_group_index(pi, rpath)
                if idx is None or len(idx.step_ids) == 0:
                    continue
                pos = _select_step_indices(idx.times, np, t_min, t_max, stride)
                local_pairs = [(j, idx.row_map[t]) for j, t in enumerate(tags) if t in idx.row_map]
                if not local_pairs:
                    part_results.append(
                        (
                            idx.step_ids[pos],
                            idx.times[pos],
                            [],
                            np.empty((len(pos), 0, idx.ncomp), dtype=np.float64),
                            idx.ncomp,
                        )
                    )
                    continue
                out_cols = [p[0] for p in local_pairs]
                src_rows = [p[1] for p in local_pairs]
                vals = _read_rows_from_group(
                    h[rpath]["DATA"], idx, pos, src_rows, self._mmaps[pi], np, use_mmap=eff_mmap
                )
                part_results.append((idx.step_ids[pos], idx.times[pos], out_cols, vals, idx.ncomp))

        if not part_results:
            raise KeyError(f"No data found for nodal result '{h5_name}' in {sg}")

        # Align across partitions on sorted union of step IDs
        step_time_map: Dict[int, float] = {}
        ncomp = part_results[0][4]
        for sids, tms, _, _, nc in part_results:
            ncomp = nc
            for s, t in zip(sids.tolist(), tms.tolist()):
                if s not in step_time_map:
                    step_time_map[s] = t

        sorted_steps = np.array(sorted(step_time_map.keys()), dtype=np.int64)
        times = np.array([step_time_map[int(s)] for s in sorted_steps.tolist()], dtype=np.float64)
        step_to_ti = {int(s): i for i, s in enumerate(sorted_steps.tolist())}

        acc = np.zeros((len(sorted_steps), len(tags), ncomp), dtype=np.float64)
        cnt = np.zeros((len(sorted_steps), len(tags), 1), dtype=np.float64)

        for sids, _, out_cols, vals, _ in part_results:
            if not out_cols or len(sids) == 0:
                continue
            out_cols_arr = np.asarray(out_cols, dtype=np.intp)
            if len(sids) == len(sorted_steps) and np.array_equal(sids, sorted_steps):
                acc[:, out_cols_arr, :] += vals
                cnt[:, out_cols_arr, 0] += 1.0
            else:
                row_pos = np.array([step_to_ti[int(s)] for s in sids.tolist()], dtype=np.intp)
                acc[np.ix_(row_pos, out_cols_arr)] += vals
                cnt[np.ix_(row_pos, out_cols_arr, [0])] += 1.0

        if op == "avg":
            mask = cnt > 0.0
            acc = np.where(mask, acc / np.where(mask, cnt, 1.0), np.nan)
        else:
            acc = np.where(cnt > 0.0, acc, np.nan)

        if component is not None:
            acc = acc[:, :, int(component)]
        if scalar_node:
            acc = acc[:, 0]
        if return_steps:
            return sorted_steps, times, acc
        return times, acc

    def get_element_history(
        self,
        result_name: str,
        elem_tags: Optional[Union[int, Sequence[int]]] = None,
        *,
        stage: Optional[int] = None,
        header: Optional[str] = None,
        component: Optional[int] = None,
        t_min: Optional[float] = None,
        t_max: Optional[float] = None,
        stride: int = 1,
        workers: Union[int, str] = 1,
        use_mmap: Optional[bool] = None,
        backend: Optional[str] = None,
        return_steps: bool = False,
    ) -> Union[Tuple[Any, Any], Tuple[Any, Any, Any]]:
        """Extract element result time history across single or multi-part ``.mpco`` files.

        Supports all OpenSees ``MPCORecorder -E`` results (e.g. ``"force"``,
        ``"localForce"``, ``"deformation"``, ``"section.force"``,
        ``"section.deformation"``, ``"material.stress"``, ``"material.strain"``).

        Parameters
        ----------
        result_name : str
            Exact HDF5 group name under ``RESULTS/ON_ELEMENTS/`` (e.g. ``"force"``).
        elem_tags : int, sequence of int, or None
            Element tag(s) to extract. If ``None``, extracts all elements in the
            selected *header* (or all matching headers with identical column count).
        stage : int, optional
            ``MODEL_STAGE`` index (defaults to the last stage).
        header : str, optional
            Specific element-type subgroup name (see :meth:`element_headers`).
            Required only if requested elements span headers with differing
            ``NUM_COLUMNS``.
        component : int, optional
            Optional 0-based column slice.
        t_min, t_max : float, optional
            Optional inclusive time window filter.
        stride : int
            Keep every *stride*-th step (default ``1``).
        workers : int or "auto"
            Parallel worker processes for multi-partition ``.mpco`` files.
        use_mmap : bool, optional
            Override reader-level ``use_mmap`` setting.
        return_steps : bool
            If ``True``, returns ``(step_ids, times, values)``.
        """
        np = self._np
        sg = self._resolve_stage(stage)
        eff_mmap = self.use_mmap if use_mmap is None else bool(use_mmap)

        headers_meta = self.element_headers(result_name, stage=stage)
        if not headers_meta:
            raise KeyError(f"No data found for element result '{result_name}' in {sg}")

        if header is not None and header not in headers_meta:
            raise KeyError(
                f"Element header '{header}' not found under '{result_name}'. "
                f"Available: {sorted(headers_meta.keys())}"
            )

        if elem_tags is None:
            if header is not None:
                tags = list(headers_meta[header]["element_ids"])
            else:
                col_counts = {
                    m["num_columns"] for m in headers_meta.values() if m["num_columns"] is not None
                }
                if len(col_counts) > 1:
                    raise ValueError(
                        f"Element result '{result_name}' has headers with different column counts: "
                        f"{ {k: v['num_columns'] for k, v in headers_meta.items()} }. "
                        "Specify header=... or explicit elem_tags=..."
                    )
                all_eids = set()
                for m in headers_meta.values():
                    all_eids.update(m["element_ids"])
                tags = sorted(all_eids)
            scalar_elem = False
        else:
            scalar_elem = isinstance(elem_tags, (int, np.integer))
            tags = [int(elem_tags)] if scalar_elem else [int(t) for t in elem_tags]

        # Level-3 Rust (PyO3 + memmap2 + rayon) fast path for element histories
        if self._should_try_rust(eff_mmap, backend):
            base = f"{sg}/RESULTS/ON_ELEMENTS/{result_name}"
            rust_entries: List[Tuple[str, _DatasetGroupIndex, Any, List[int], List[int]]] = []
            found_ncomps = set()
            found_headers_info = set()
            for pi, h in enumerate(self._handles):
                if base not in h:
                    continue
                parent = h[base]
                hnames = [header] if header is not None else sorted(parent.keys())
                for hname in hnames:
                    if hname not in parent:
                        continue
                    rpath = f"{base}/{hname}"
                    idx = self._get_group_index(pi, rpath)
                    if idx is None or len(idx.step_ids) == 0:
                        continue
                    local_pairs = [(j, idx.row_map[t]) for j, t in enumerate(tags) if t in idx.row_map]
                    if not local_pairs:
                        continue
                    pos = _select_step_indices(idx.times, np, t_min, t_max, stride)
                    out_cols = [p[0] for p in local_pairs]
                    src_rows = [p[1] for p in local_pairs]
                    found_ncomps.add(idx.ncomp)
                    found_headers_info.add(f"{hname} ({idx.ncomp} cols)")
                    rust_entries.append((self._rust_file_arg(pi), idx, pos, src_rows, out_cols))

            if not rust_entries:
                raise KeyError(
                    f"None of the requested element tags {tags[:10]} found under '{result_name}' in {sg}"
                )
            if len(found_ncomps) > 1:
                raise ValueError(
                    f"Requested elements span headers with differing column counts: "
                    f"{sorted(found_headers_info)}. Specify header=... or query each element type separately."
                )

            plan = self._prepare_rust_multipart_plan(rust_entries)
            if plan is not None:
                sorted_steps, times, rkw = plan
                out = _mpco_fast.read_multipart_mmap(
                    rkw["file_paths"],
                    rkw["offsets_list"],
                    rkw["n_rows_list"],
                    rkw["n_comp"],
                    rkw["src_rows_list"],
                    rkw["out_cols_list"],
                    rkw["step_row_maps_list"],
                    rkw["n_total_steps"],
                    len(tags),
                    reduce_op="overwrite",
                    is_f32=rkw["is_f32"],
                )
                if component is not None:
                    out = out[:, :, int(component)]
                if scalar_elem:
                    out = out[:, 0]
                if return_steps:
                    return sorted_steps, times, out
                return times, out

        n_workers = _resolve_workers(workers, len(self.files))
        chunks: List[Tuple[str, Any, Any, List[int], Any, int]] = []

        if n_workers > 1 and len(self.files) > 1:
            tasks = [
                (p, sg, result_name, header, tags, t_min, t_max, stride, eff_mmap)
                for p in self.files
            ]
            with concurrent.futures.ProcessPoolExecutor(
                max_workers=n_workers,
                mp_context=multiprocessing.get_context("spawn"),
            ) as ex:
                for part_list in ex.map(_read_partition_element_worker, tasks):
                    chunks.extend(part_list)
        else:
            base = f"{sg}/RESULTS/ON_ELEMENTS/{result_name}"
            for pi, h in enumerate(self._handles):
                if base not in h:
                    continue
                parent = h[base]
                hnames = [header] if header is not None else sorted(parent.keys())
                for hname in hnames:
                    if hname not in parent:
                        continue
                    rpath = f"{base}/{hname}"
                    idx = self._get_group_index(pi, rpath)
                    if idx is None or len(idx.step_ids) == 0:
                        continue
                    local_pairs = [(j, idx.row_map[t]) for j, t in enumerate(tags) if t in idx.row_map]
                    if not local_pairs:
                        continue
                    pos = _select_step_indices(idx.times, np, t_min, t_max, stride)
                    out_cols = [p[0] for p in local_pairs]
                    src_rows = [p[1] for p in local_pairs]
                    vals = _read_rows_from_group(
                        h[rpath]["DATA"], idx, pos, src_rows, self._mmaps[pi], np, use_mmap=eff_mmap
                    )
                    chunks.append((hname, idx.step_ids[pos], idx.times[pos], out_cols, vals, idx.ncomp))

        if not chunks:
            raise KeyError(
                f"None of the requested element tags {tags[:10]} found under '{result_name}' in {sg}"
            )

        ncomps = {c[5] for c in chunks}
        if len(ncomps) > 1:
            found_headers = sorted({f"{c[0]} ({c[5]} cols)" for c in chunks})
            raise ValueError(
                f"Requested elements span headers with differing column counts: {found_headers}. "
                "Specify header=... or query each element type separately."
            )
        ncomp = next(iter(ncomps))

        step_time_map: Dict[int, float] = {}
        for _, sids, tms, _, _, _ in chunks:
            for s, t in zip(sids.tolist(), tms.tolist()):
                if s not in step_time_map:
                    step_time_map[s] = t

        sorted_steps = np.array(sorted(step_time_map.keys()), dtype=np.int64)
        times = np.array([step_time_map[int(s)] for s in sorted_steps.tolist()], dtype=np.float64)
        step_to_ti = {int(s): i for i, s in enumerate(sorted_steps.tolist())}

        out = np.full((len(sorted_steps), len(tags), ncomp), np.nan, dtype=np.float64)
        for _, sids, _, out_cols, vals, _ in chunks:
            if not out_cols or len(sids) == 0:
                continue
            out_cols_arr = np.asarray(out_cols, dtype=np.intp)
            if len(sids) == len(sorted_steps) and np.array_equal(sids, sorted_steps):
                out[:, out_cols_arr, :] = vals
            else:
                row_pos = np.array([step_to_ti[int(s)] for s in sids.tolist()], dtype=np.intp)
                out[np.ix_(row_pos, out_cols_arr)] = vals

        if component is not None:
            out = out[:, :, int(component)]
        if scalar_elem:
            out = out[:, 0]
        if return_steps:
            return sorted_steps, times, out
        return times, out

    def get_nodal_envelopes(
        self,
        result_name: str,
        node_tags: Optional[Union[int, Sequence[int]]] = None,
        *,
        stage: Optional[int] = None,
        component: Optional[int] = None,
        boundary_reduce: str = "auto",
        t_min: Optional[float] = None,
        t_max: Optional[float] = None,
        stride: int = 1,
        workers: Union[int, str] = 1,
        use_mmap: Optional[bool] = None,
        backend: Optional[str] = None,
    ) -> Tuple[Any, "EnvelopeResult"]:
        """Compute nodal envelopes across single or multi-part ``.mpco`` files.

        When the Level-3 Rust ``mpco_fast`` backend is active, computes envelopes
        in a **single low-RAM streaming pass** directly from memory-mapped ``.mpco``
        files without ever allocating the full ``(n_steps, n_nodes, n_comp)`` tensor!
        """
        np = self._np
        sg = self._resolve_stage(stage)
        h5_name = _resolve_nodal_result_name(result_name)
        eff_mmap = self.use_mmap if use_mmap is None else bool(use_mmap)

        if node_tags is None:
            all_ids, _ = self.nodes(stage=stage)
            scalar_node = False
            tags = [int(t) for t in all_ids.tolist()]
        else:
            scalar_node = isinstance(node_tags, (int, np.integer))
            tags = [int(node_tags)] if scalar_node else [int(t) for t in node_tags]

        if boundary_reduce == "auto":
            op = "sum" if h5_name in _SUM_H5_NODAL_RESULTS else "avg"
        elif boundary_reduce in ("avg", "sum"):
            op = boundary_reduce
        else:
            raise ValueError("boundary_reduce must be 'auto', 'avg', or 'sum'")

        if self._should_try_rust(eff_mmap, backend):
            rpath = f"{sg}/RESULTS/ON_NODES/{h5_name}"
            rust_entries: List[Tuple[str, _DatasetGroupIndex, Any, List[int], List[int]]] = []
            for pi in range(len(self._handles)):
                idx = self._get_group_index(pi, rpath)
                if idx is None or len(idx.step_ids) == 0:
                    continue
                pos = _select_step_indices(idx.times, np, t_min, t_max, stride)
                local_pairs = [(j, idx.row_map[t]) for j, t in enumerate(tags) if t in idx.row_map]
                out_cols = [p[0] for p in local_pairs]
                src_rows = [p[1] for p in local_pairs]
                rust_entries.append((self._rust_file_arg(pi), idx, pos, src_rows, out_cols))

            if not rust_entries:
                raise KeyError(f"No data found for nodal result '{h5_name}' in {sg}")

            plan = self._prepare_rust_multipart_plan(rust_entries)
            if plan is not None and len(plan[0]) > 0 and len(tags) > 0:
                _, times, rkw = plan
                vmax, vmin, abs_max, residual, idx_abs, nonfinite = _mpco_fast.envelopes_mmap_multipart(
                    rkw["file_paths"],
                    rkw["offsets_list"],
                    rkw["n_rows_list"],
                    rkw["n_comp"],
                    rkw["src_rows_list"],
                    rkw["out_cols_list"],
                    rkw["step_row_maps_list"],
                    rkw["n_total_steps"],
                    len(tags),
                    reduce_op=op,
                    is_f32=rkw["is_f32"],
                )
                t_at_abs = times[idx_abs]
                all_nan = ~np.isfinite(abs_max)
                if np.any(all_nan):
                    t_at_abs = np.where(all_nan, np.nan, t_at_abs)

                if component is not None:
                    c = int(component)
                    vmax = vmax[:, c]
                    vmin = vmin[:, c]
                    abs_max = abs_max[:, c]
                    residual = residual[:, c]
                    idx_abs = idx_abs[:, c]
                    t_at_abs = t_at_abs[:, c]
                if scalar_node:
                    vmax = vmax[0]
                    vmin = vmin[0]
                    abs_max = abs_max[0]
                    residual = residual[0]
                    idx_abs = idx_abs[0]
                    t_at_abs = t_at_abs[0]

                return times, EnvelopeResult(
                    max=vmax,
                    min=vmin,
                    abs_max=abs_max,
                    residual=residual,
                    idx_at_abs_max=idx_abs,
                    t_at_abs_max=t_at_abs,
                    n_steps=int(len(times)),
                    nonfinite_count=int(nonfinite),
                )

        # Fallback: Level-1 extraction + NumPy compute_envelopes
        times, vals = self.get_nodal_history(
            result_name,
            node_tags,
            stage=stage,
            component=component,
            boundary_reduce=boundary_reduce,
            t_min=t_min,
            t_max=t_max,
            stride=stride,
            workers=workers,
            use_mmap=use_mmap,
            backend="python",
        )
        return times, compute_envelopes(vals, times=times)


# ---------------------------------------------------------------------------
# Level-1 Vectorized Structural Engineering Post-Processing
# ---------------------------------------------------------------------------

@dataclass
class EnvelopeResult:
    """Vectorized time-history envelope summary along axis 0 (time)."""

    max: Any
    min: Any
    abs_max: Any
    residual: Any
    idx_at_abs_max: Any
    t_at_abs_max: Optional[Any]
    n_steps: int
    nonfinite_count: int


@dataclass
class StoryDriftResult:
    """Vectorized inter-story drift ratio (IDR) results across one or more stories."""

    times: Any  # (n_steps,)
    story_names: Tuple[str, ...]
    drifts: Any  # (n_steps, n_stories), signed IDR = (u_top - u_bot) / height
    peak_abs_drift: Any  # (n_stories,)
    peak_time: Any  # (n_stories,)
    residual_drift: Any  # (n_stories,)
    max_drift: float
    critical_story: str


@dataclass
class HystereticEnergyResult:
    """Vectorized trapezoidal hysteretic energy :math:`E_h(t) = \\int F\\,du`."""

    cumulative: Any  # same shape as inputs (or component-summed), E_cum[0] = 0
    incremental: Any  # dE per step, shape (n_steps - 1, ...)
    total: Any  # cumulative[-1]
    peak: Any  # max(cumulative, axis=0)
    times: Optional[Any]
    nonfinite_count: int


def compute_envelopes(values: Any, *, times: Optional[Any] = None) -> EnvelopeResult:
    """Compute vectorized envelopes (``max``, ``min``, ``abs_max``, ``residual``) along time axis 0.

    Explicitly audits non-finite entries (NaN / Inf) and computes envelopes over
    finite entries so a single missing step does not silently poison all peaks.
    """
    import numpy as np

    arr = np.asarray(values, dtype=np.float64)
    if arr.ndim == 0 or arr.shape[0] == 0:
        raise ValueError("compute_envelopes expects a non-empty array with time along axis 0.")

    finite_mask = np.isfinite(arr)
    nonfinite_count = int(arr.size - int(np.count_nonzero(finite_mask)))
    clean = np.where(finite_mask, arr, np.nan)

    with np.errstate(all="ignore"):
        vmax = np.nanmax(clean, axis=0)
        vmin = np.nanmin(clean, axis=0)
        abs_arr = np.abs(clean)
        abs_max = np.nanmax(abs_arr, axis=0)

    # Safe argmax even when an entire column is NaN
    safe_abs = np.where(np.isfinite(abs_arr), abs_arr, -1.0)
    idx_abs = np.argmax(safe_abs, axis=0)

    t_at_abs = None
    if times is not None:
        t_arr = np.asarray(times, dtype=np.float64)
        if t_arr.shape[0] != arr.shape[0]:
            raise ValueError("times length must match values.shape[0].")
        t_at_abs = t_arr[idx_abs]
        all_nan = ~np.any(finite_mask, axis=0)
        if np.ndim(all_nan) == 0:
            if bool(all_nan):
                t_at_abs = np.nan
        elif np.any(all_nan):
            t_at_abs = np.where(all_nan, np.nan, t_at_abs)

    return EnvelopeResult(
        max=vmax,
        min=vmin,
        abs_max=abs_max,
        residual=arr[-1],
        idx_at_abs_max=idx_abs,
        t_at_abs_max=t_at_abs,
        n_steps=int(arr.shape[0]),
        nonfinite_count=nonfinite_count,
    )


def _normalize_story_spec(story: Any) -> Tuple[str, int, int, float, int]:
    """Normalize ``StoryDriftDef``, dict, or 5-tuple to ``(name, bot, top, height, comp0)``.

    Note: ``StoryDriftDef.dof`` is 1-based (OpenSees convention: 1=X, 2=Y, 3=Z),
    which is converted to 0-based component index ``dof - 1``. Dicts may specify
    either ``component`` (0-based) or ``dof`` (1-based).
    """
    if isinstance(story, dict):
        name = str(story["name"])
        bot = int(story["bot_node"])
        top = int(story["top_node"])
        height = float(story["height"])
        if "component" in story:
            comp = int(story["component"])
        else:
            comp = int(story.get("dof", 1)) - 1
    elif hasattr(story, "bot_node") and hasattr(story, "top_node"):
        # Compatible with opensees_stko.edp_observer.StoryDriftDef
        name = str(getattr(story, "name"))
        bot = int(getattr(story, "bot_node"))
        top = int(getattr(story, "top_node"))
        height = float(getattr(story, "height"))
        comp = int(getattr(story, "dof", 1)) - 1
    else:
        name, bot, top, height, dof = story
        name = str(name)
        bot = int(bot)
        top = int(top)
        height = float(height)
        comp = int(dof) - 1

    if height <= 0.0:
        raise ValueError(f"Story '{name}' height must be > 0, got {height}")
    if comp < 0:
        raise ValueError(f"Story '{name}' component index must be >= 0 (dof >= 1), got {comp}")
    return name, bot, top, height, comp


def compute_interstory_drift(
    reader: MPCOReader,
    stories: Sequence[Any],
    *,
    stage: Optional[int] = None,
    result_name: str = "displacement",
    t_min: Optional[float] = None,
    t_max: Optional[float] = None,
    stride: int = 1,
    workers: Union[int, str] = 1,
) -> StoryDriftResult:
    """Compute vectorized inter-story drift ratios (IDR) directly from an :class:`MPCOReader`.

    Reads ONLY the unique union of ``bot_node`` and ``top_node`` tags across all
    stories in a single fast ``mmap`` pass.

    Parameters
    ----------
    reader : MPCOReader
        Open reader instance.
    stories : sequence of StoryDriftDef, dict, or ``(name, bot_node, top_node, height, dof_1based)``
        Story definitions (directly compatible with :class:`opensees_stko.StoryDriftDef`).
    """
    import numpy as np

    if not stories:
        raise ValueError("stories must be a non-empty sequence.")

    specs = [_normalize_story_spec(s) for s in stories]
    unique_nodes = sorted({n for _, bot, top, _, _ in specs for n in (bot, top)})
    node_to_col = {nid: i for i, nid in enumerate(unique_nodes)}

    times, disp = reader.get_nodal_history(
        result_name,
        unique_nodes,
        stage=stage,
        t_min=t_min,
        t_max=t_max,
        stride=stride,
        workers=workers,
    )
    if disp.ndim == 2:
        disp = disp[:, :, None]

    n_steps = disp.shape[0]
    n_stories = len(specs)
    names = tuple(s[0] for s in specs)
    for name, _, _, _, comp in specs:
        if comp >= disp.shape[2]:
            raise IndexError(
                f"Story '{name}' requested component {comp} (dof {comp + 1}), "
                f"but '{result_name}' has only {disp.shape[2]} component(s)."
            )

    if HAS_RUST_BACKEND and _mpco_fast is not None and reader.backend != "python":
        disp_c = np.ascontiguousarray(disp, dtype=np.float64)
        bot_cols = np.array([node_to_col[b] for _, b, _, _, _ in specs], dtype=np.int64)
        top_cols = np.array([node_to_col[t] for _, _, t, _, _ in specs], dtype=np.int64)
        heights = np.array([h for _, _, _, h, _ in specs], dtype=np.float64)
        comp_idx = np.array([c for _, _, _, _, c in specs], dtype=np.int64)
        drifts, peak_abs, idx_abs, residual = _mpco_fast.interstory_drifts_f64(
            disp_c, bot_cols, top_cols, heights, comp_idx
        )
        peak_time = np.where(np.isfinite(peak_abs), times[idx_abs], np.nan)
    else:
        drifts = np.empty((n_steps, n_stories), dtype=np.float64)
        for si, (_, bot, top, height, comp) in enumerate(specs):
            drifts[:, si] = (disp[:, node_to_col[top], comp] - disp[:, node_to_col[bot], comp]) / height
        env = compute_envelopes(drifts, times=times)
        peak_abs = np.asarray(env.abs_max, dtype=np.float64)
        peak_time = np.asarray(env.t_at_abs_max, dtype=np.float64)
        residual = np.asarray(env.residual, dtype=np.float64)

    crit_idx = int(np.nanargmax(peak_abs)) if np.any(np.isfinite(peak_abs)) else 0

    return StoryDriftResult(
        times=times,
        story_names=names,
        drifts=drifts,
        peak_abs_drift=peak_abs,
        peak_time=peak_time,
        residual_drift=residual,
        max_drift=float(peak_abs[crit_idx]) if len(peak_abs) > 0 else float("nan"),
        critical_story=names[crit_idx],
    )


def compute_hysteretic_energy(
    force: Any,
    disp: Any,
    *,
    times: Optional[Any] = None,
    sum_components: bool = True,
    use_rust: Optional[bool] = None,
) -> HystereticEnergyResult:
    """Compute vectorized trapezoidal hysteretic energy :math:`E_h(t) = \\int F\\,du`.

    Automatically uses the Level-3 Rust ``mpco_fast.hysteretic_energy_f64`` kernel
    when installed (disable via ``use_rust=False``).

    Parameters
    ----------
    force, disp : array-like
        Matching shapes with time along axis 0:
        * ``(n_steps,)`` — single scalar force-displacement pair.
        * ``(n_steps, n_items)`` — multiple elements/stories simultaneously.
        * ``(n_steps, n_items, n_dof)`` — multi-DOF element force & deformation;
          when ``sum_components=True`` (default), work is summed across the last
          axis (``n_dof``) to yield scalar energy per item.
    times : array-like, optional
        Optional time vector attached to the result.
    sum_components : bool
        For 3D arrays ``(n_steps, n_items, n_dof)``, sum work over ``n_dof``.
    use_rust : bool, optional
        Force or disable the Rust ``mpco_fast`` kernel (default: auto).
    """
    import numpy as np

    f = np.ascontiguousarray(force, dtype=np.float64)
    u = np.ascontiguousarray(disp, dtype=np.float64)
    if f.shape != u.shape:
        raise ValueError(f"force shape {f.shape} and disp shape {u.shape} must match.")
    if f.ndim == 0 or f.shape[0] < 2:
        raise ValueError("force and disp must have at least 2 time steps along axis 0.")

    eff_rust = HAS_RUST_BACKEND if use_rust is None else bool(use_rust)
    if eff_rust and HAS_RUST_BACKEND and _mpco_fast is not None:
        cum, dE, tot, peak, nonfinite_count = _mpco_fast.hysteretic_energy_f64(
            f, u, sum_components=bool(sum_components)
        )
        if f.ndim == 1:
            tot = float(tot)
            peak = float(peak)
        t_out = np.asarray(times, dtype=np.float64) if times is not None else None
        return HystereticEnergyResult(
            cumulative=cum,
            incremental=dE,
            total=tot,
            peak=peak,
            times=t_out,
            nonfinite_count=int(nonfinite_count),
        )

    nonfinite_count = int(np.count_nonzero(~np.isfinite(f) | ~np.isfinite(u)))

    # Trapezoidal increment: dE_i = 0.5 * (F_i + F_{i-1}) * (u_i - u_{i-1})
    dE = 0.5 * (f[1:] + f[:-1]) * (u[1:] - u[:-1])
    if sum_components and dE.ndim >= 3:
        dE = np.sum(dE, axis=-1)

    cum = np.zeros((f.shape[0],) + dE.shape[1:], dtype=np.float64)
    np.cumsum(dE, axis=0, out=cum[1:])

    with np.errstate(all="ignore"):
        peak = np.nanmax(cum, axis=0)

    t_out = np.asarray(times, dtype=np.float64) if times is not None else None
    return HystereticEnergyResult(
        cumulative=cum,
        incremental=dE,
        total=cum[-1],
        peak=peak,
        times=t_out,
        nonfinite_count=nonfinite_count,
    )


def compute_base_shear(
    reader: MPCOReader,
    base_nodes: Sequence[int],
    *,
    component: int = 0,
    stage: Optional[int] = None,
    include_inertia: bool = False,
    negate: bool = True,
    t_min: Optional[float] = None,
    t_max: Optional[float] = None,
    stride: int = 1,
    workers: Union[int, str] = 1,
) -> Tuple[Any, Any]:
    """Compute total base shear time history summed across *base_nodes*.

    Automatically uses ``SUM`` boundary reduction across MPI partitions.
    When ``negate=True`` (default), returns ``-sum(reaction)`` so positive
    base shear matches the positive lateral load direction.
    """
    import numpy as np

    rname = "reactionForceIncludingInertia" if include_inertia else "reactionForce"
    times, react = reader.get_nodal_history(
        rname,
        list(base_nodes),
        stage=stage,
        component=component,
        boundary_reduce="sum",
        t_min=t_min,
        t_max=t_max,
        stride=stride,
        workers=workers,
    )
    v_base = np.nansum(react, axis=1)
    if negate:
        v_base = -v_base
    return times, v_base
