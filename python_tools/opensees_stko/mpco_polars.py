"""
mpco_polars.py
==============
Level-2 high-throughput post-processing pipeline for OpenSees ``MPCORecorder``
databases on HPC clusters and workstations:

1. **Parallel ``MPCO -> Parquet`` ETL** (:func:`export_mpco_to_parquet`,
   :func:`export_suite_to_parquet`, CLI ``stko-mpco-export``):

   * Extracts selected nodal results, element results, inter-story drifts,
     and/or base shear from single or multi-partition ``.mpco`` databases
     using Level-1 zero-copy ``mmap`` reads (:class:`opensees_stko.MPCOReader`).
   * Transposes from HDF5 step-major layout (thousands of ``STEP_*`` datasets)
     into compact, typed, ZSTD-compressed **Apache Parquet** columnar tables
     (typically 10x-100x smaller than raw ``.mpco`` files).
   * Scales across **dozens or hundreds of earthquake records** (IDA/MSA/NLTH
     suites via ``runs.json`` or explicit run lists) using lock-free multi-process
     parallelism (``ProcessPoolExecutor``) with optional resumable
     ``skip_existing=True`` and ``float32`` storage.

2. **Polars (Rust) Lazy Analytics Engine** (:class:`MPCOParquetAnalytics`,
   :func:`compute_drifts_polars`, :func:`compute_hysteretic_energy_polars`,
   :func:`join_and_compute_hysteretic_energy_polars`,
   :func:`compute_envelopes_polars`, :func:`compute_ida_summary_polars`):

   * Scans single or multi-record Parquet datasets lazily via
     ``pl.scan_parquet(...)`` with automatic predicate pushdown, projection
     pushdown, multi-core Rust ``rayon`` execution, and ``engine="streaming"``
     for out-of-core multi-GB datasets.
   * Pure Polars expression pipelines (zero Python loops in hot paths) for
     inter-story drifts, trapezoidal hysteretic energies, peak/residual
     envelopes (with non-finite auditing), and IDA/MSA per-IM statistics
     (median, 16th/84th percentiles, mean, std, collapse probability).

Requires ``h5py`` + ``numpy`` plus ``polars`` (recommended) or ``pyarrow``
(fallback for Parquet writing). Install via::

    pip install -e "python_tools[fast]"
"""

from __future__ import annotations

import argparse
import concurrent.futures
import datetime
import glob
import json
import multiprocessing
import os
import re
import sys
from dataclasses import dataclass, field
from typing import Any, Dict, Iterable, List, Optional, Sequence, Tuple, Union

from .mpco import (
    MPCOReader,
    _normalize_story_spec,
    _resolve_nodal_result_name,
    _resolve_workers,
    compute_base_shear,
    compute_interstory_drift,
)


# ---------------------------------------------------------------------------
# Internal helpers
# ---------------------------------------------------------------------------

_SAFE_NAME_RE = re.compile(r"[^A-Za-z0-9._-]+")


def _safe_token(text: str) -> str:
    cleaned = _SAFE_NAME_RE.sub("_", str(text).strip())
    return cleaned.strip("._") or "item"


def _require_polars() -> Any:
    try:
        import polars as pl
    except ImportError as exc:
        raise ImportError(
            "Polars analytics require the 'polars' package (Rust DataFrame engine). "
            "Install via: pip install polars   (or: pip install -e 'python_tools[fast]')"
        ) from exc
    return pl


def _write_table_parquet(
    columns: Dict[str, Any],
    out_path: str,
    *,
    compression: str = "zstd",
    compression_level: Optional[int] = 3,
    float_dtype: str = "float64",
) -> int:
    """Write a column dict of NumPy arrays / Python scalars to Parquet.

    Uses ``polars`` when available, falling back cleanly to ``pyarrow.parquet``
    if only ``pyarrow`` is installed on a compute node.
    """
    import numpy as np

    if float_dtype not in ("float64", "float32"):
        raise ValueError(f"float_dtype must be 'float64' or 'float32', got {float_dtype!r}")
    target_float = np.float32 if float_dtype == "float32" else np.float64

    parent = os.path.dirname(os.path.abspath(out_path))
    if parent:
        os.makedirs(parent, exist_ok=True)

    # Convert floating value columns (keeping time & im in float64 for precision)
    casted: Dict[str, Any] = {}
    n_rows = 0
    for k, v in columns.items():
        arr = np.asarray(v)
        n_rows = len(arr)
        if arr.dtype.kind == "f" and k not in ("time", "im"):
            arr = arr.astype(target_float, copy=False)
        casted[k] = arr

    try:
        import polars as pl

        df = pl.DataFrame(casted)
        # Ensure record_id is always Utf8 String (preserving leading zeros)
        if "record_id" in df.columns and df.schema["record_id"] != pl.String:
            df = df.with_columns(pl.col("record_id").cast(pl.String))
        kwargs: Dict[str, Any] = {"compression": compression}
        if compression_level is not None and compression in ("zstd", "gzip", "brotli"):
            kwargs["compression_level"] = int(compression_level)
        df.write_parquet(out_path, **kwargs)
        return int(df.height)
    except ImportError:
        pass

    try:
        import pyarrow as pa
        import pyarrow.parquet as pq
    except ImportError as exc:
        raise ImportError(
            "Writing Parquet requires 'polars' or 'pyarrow'. "
            "Install via: pip install polars   (or: pip install pyarrow)"
        ) from exc

    pa_cols = {}
    for k, arr in casted.items():
        if k == "record_id":
            pa_cols[k] = pa.array([str(x) for x in arr.tolist()], type=pa.string())
        else:
            pa_cols[k] = pa.array(arr)
    table = pa.table(pa_cols)
    pq_kwargs: Dict[str, Any] = {"compression": compression}
    if compression_level is not None and compression in ("zstd", "gzip", "brotli"):
        pq_kwargs["compression_level"] = int(compression_level)
    pq.write_table(table, out_path, **pq_kwargs)
    return int(n_rows)


def collect_lazy(lf: Any, *, streaming: bool = True) -> Any:
    """Execute a Polars ``LazyFrame`` using ``engine='streaming'`` when supported."""
    if not streaming:
        return lf.collect()
    try:
        return lf.collect(engine="streaming")
    except TypeError:
        # Older Polars 0.x/1.x fallback
        try:
            return lf.collect(streaming=True)
        except Exception:
            return lf.collect()
    except Exception:
        # Some query plans (e.g. complex window expressions) may fall back to in-memory
        return lf.collect()


# ---------------------------------------------------------------------------
# Export specifications
# ---------------------------------------------------------------------------

@dataclass
class MPCOExportSpec:
    """What to extract from each ``.mpco`` database during Parquet ETL.

    Parameters
    ----------
    nodal_results : sequence of str
        Nodal results to export (e.g. ``("displacement", "reactionForce")``).
    node_tags : sequence of int, optional
        Subset of node tags to extract for ``nodal_results``. If ``None``,
        exports all nodes in the model stage (prefer specifying target nodes
        on huge meshes for 10x-100x faster ETL & smaller Parquet files).
    element_results : sequence of str
        Element results to export (e.g. ``("force", "deformation")``).
    element_tags : sequence of int, optional
        Subset of element tags to extract for ``element_results``.
    element_headers : dict[str, str], optional
        Optional mapping ``{result_name: header_subgroup_name}`` when a model
        has mixed element types under the same element result name.
    stories : sequence of StoryDriftDef / dict / tuple, optional
        If provided, precomputes inter-story drifts into a ``drifts`` Parquet table.
    base_nodes : sequence of int, optional
        If provided, precomputes total base shear into a ``base_shear`` Parquet table.
    base_shear_component : int
        0-based component for base shear (default ``0`` = X).
    base_shear_include_inertia : bool
        Use ``reactionForceIncludingInertia`` instead of ``reactionForce``.
    stage : int, optional
        Specific ``MODEL_STAGE[k]`` index (defaults to the last stage).
    t_min, t_max : float, optional
        Optional inclusive time window filter.
    stride : int
        Export every *stride*-th step (default ``1``).
    float_dtype : {"float64", "float32"}
        Storage precision for response values (``time`` and ``im`` always stay
        ``float64``). ``"float32"`` cuts Parquet size roughly in half.
    compression : str
        Parquet compression codec (default ``"zstd"``).
    compression_level : int, optional
        Compression level (default ``3`` for fast ZSTD).
    """

    nodal_results: Sequence[str] = ("displacement",)
    node_tags: Optional[Sequence[int]] = None
    element_results: Sequence[str] = ()
    element_tags: Optional[Sequence[int]] = None
    element_headers: Dict[str, str] = field(default_factory=dict)
    stories: Optional[Sequence[Any]] = None
    base_nodes: Optional[Sequence[int]] = None
    base_shear_component: int = 0
    base_shear_include_inertia: bool = False
    stage: Optional[int] = None
    t_min: Optional[float] = None
    t_max: Optional[float] = None
    stride: int = 1
    float_dtype: str = "float64"
    compression: str = "zstd"
    compression_level: Optional[int] = 3


@dataclass
class MPCOExportRun:
    """Descriptor for one earthquake/analysis run in a multi-record HPC suite."""

    mpco_path: str
    record_id: str
    im: Optional[float] = None
    level_index: Optional[int] = None
    set_name: str = ""
    stage: Optional[int] = None


# ---------------------------------------------------------------------------
# Single-run & Multi-record Parallel MPCO -> Parquet ETL
# ---------------------------------------------------------------------------

def export_mpco_to_parquet(
    mpco_path: str,
    out_dir: str,
    spec: Optional[MPCOExportSpec] = None,
    *,
    record_id: str = "run_0",
    im: Optional[float] = None,
    level_index: Optional[int] = None,
    set_name: str = "",
    part_workers: Union[int, str] = 1,
    partitioned_layout: bool = False,
    skip_existing: bool = False,
) -> Dict[str, Any]:
    """Export one single or multi-partition ``.mpco`` database to Apache Parquet.

    Parameters
    ----------
    mpco_path : str
        Path (or base path) to ``.mpco`` / ``.part-*.mpco`` files.
    out_dir : str
        Destination directory for Parquet files and metadata.
    spec : MPCOExportSpec, optional
        Extraction specification (defaults to ``MPCOExportSpec()``).
    record_id : str
        Record identifier stored as string (preserving leading zeros).
    im : float, optional
        Intensity measure (e.g. Sa(T1), PGA) attached as a typed column.
    level_index : int, optional
        Optional IDA/MSA level index.
    set_name : str
        Optional record-set label.
    part_workers : int or "auto"
        Parallel workers for reading ``.part-*.mpco`` partitions of this run.
    partitioned_layout : bool
        If ``False`` (default, single run), writes ``<out_dir>/<table>.parquet``.
        If ``True`` (used by :func:`export_suite_to_parquet`), writes
        ``<out_dir>/<table>/rec_<safe_record_id>.parquet`` for lock-free
        multi-record scanning via ``pl.scan_parquet("<out_dir>/<table>/*.parquet")``.
    skip_existing : bool
        Skip writing tables whose target Parquet file already exists on disk.

    Returns
    -------
    dict
        Summary dictionary with exported table paths, row counts, and stage ID.
    """
    import numpy as np

    cfg = spec if spec is not None else MPCOExportSpec()
    os.makedirs(out_dir, exist_ok=True)
    rec_str = str(record_id)
    rec_tok = _safe_token(rec_str)

    def _target_path(table_name: str) -> str:
        if partitioned_layout:
            return os.path.join(out_dir, table_name, f"rec_{rec_tok}.parquet")
        return os.path.join(out_dir, f"{table_name}.parquet")

    exported: Dict[str, Dict[str, Any]] = {}

    with MPCOReader(mpco_path) as reader:
        all_stages = reader.stages()
        if not all_stages:
            raise ValueError(f"No MODEL_STAGE[k] found in '{mpco_path}'")
        stage_id = all_stages[-1] if cfg.stage is None else int(cfg.stage)

        def _meta_cols(n: int) -> Dict[str, Any]:
            cols: Dict[str, Any] = {
                "record_id": np.full(n, rec_str, dtype=object),
                "im": np.full(n, np.nan if im is None else float(im), dtype=np.float64),
                "level_index": np.full(
                    n, -1 if level_index is None else int(level_index), dtype=np.int32
                ),
                "stage": np.full(n, stage_id, dtype=np.int32),
            }
            if set_name:
                cols["set_name"] = np.full(n, str(set_name), dtype=object)
            return cols

        # 1. Nodal results
        for rname in cfg.nodal_results:
            h5_name = _resolve_nodal_result_name(rname)
            tname = f"nodal_{_safe_token(h5_name)}"
            out_path = _target_path(tname)
            if skip_existing and os.path.isfile(out_path):
                exported[tname] = {"path": out_path, "rows": -1, "skipped": True}
                continue

            if cfg.node_tags is None:
                all_ids, _ = reader.nodes(stage=stage_id)
                tags_list = [int(t) for t in all_ids.tolist()]
            else:
                tags_list = [int(t) for t in cfg.node_tags]
            if not tags_list:
                continue

            step_ids, times, vals = reader.get_nodal_history(
                rname,
                tags_list,
                stage=stage_id,
                t_min=cfg.t_min,
                t_max=cfg.t_max,
                stride=cfg.stride,
                workers=part_workers,
                return_steps=True,
            )
            if vals.ndim == 2:
                vals = vals[:, :, None]
            n_steps, n_nodes, n_comp = vals.shape
            n_total = n_steps * n_nodes

            # Vectorized long-by-(step, node), wide-by-component layout (zero Python loops)
            cols = _meta_cols(n_total)
            cols["step"] = np.repeat(step_ids.astype(np.int32), n_nodes)
            cols["time"] = np.repeat(times.astype(np.float64), n_nodes)
            cols["node"] = np.tile(np.asarray(tags_list, dtype=np.int32), n_steps)
            flat = vals.reshape(n_total, n_comp)
            for ci in range(n_comp):
                cols[f"c{ci}"] = flat[:, ci]

            nrows = _write_table_parquet(
                cols,
                out_path,
                compression=cfg.compression,
                compression_level=cfg.compression_level,
                float_dtype=cfg.float_dtype,
            )
            exported[tname] = {"path": out_path, "rows": nrows, "n_components": n_comp}

        # 2. Element results
        for ename in cfg.element_results:
            tname = f"elem_{_safe_token(ename)}"
            out_path = _target_path(tname)
            if skip_existing and os.path.isfile(out_path):
                exported[tname] = {"path": out_path, "rows": -1, "skipped": True}
                continue

            header = cfg.element_headers.get(ename)
            if cfg.element_tags is None:
                hmeta = reader.element_headers(ename, stage=stage_id)
                if header is not None:
                    etags = list(hmeta[header]["element_ids"])
                else:
                    all_eids = set()
                    for m in hmeta.values():
                        all_eids.update(m["element_ids"])
                    etags = sorted(all_eids)
            else:
                etags = [int(t) for t in cfg.element_tags]
            if not etags:
                continue

            step_ids, times, vals = reader.get_element_history(
                ename,
                etags,
                stage=stage_id,
                header=header,
                t_min=cfg.t_min,
                t_max=cfg.t_max,
                stride=cfg.stride,
                workers=part_workers,
                return_steps=True,
            )
            if vals.ndim == 2:
                vals = vals[:, :, None]
            n_steps, n_elems, n_comp = vals.shape
            n_total = n_steps * n_elems

            cols = _meta_cols(n_total)
            cols["step"] = np.repeat(step_ids.astype(np.int32), n_elems)
            cols["time"] = np.repeat(times.astype(np.float64), n_elems)
            cols["element"] = np.tile(np.asarray(etags, dtype=np.int32), n_steps)
            flat = vals.reshape(n_total, n_comp)
            for ci in range(n_comp):
                cols[f"c{ci}"] = flat[:, ci]

            nrows = _write_table_parquet(
                cols,
                out_path,
                compression=cfg.compression,
                compression_level=cfg.compression_level,
                float_dtype=cfg.float_dtype,
            )
            exported[tname] = {"path": out_path, "rows": nrows, "n_components": n_comp}

        # 3. Precomputed inter-story drifts
        if cfg.stories:
            tname = "drifts"
            out_path = _target_path(tname)
            if skip_existing and os.path.isfile(out_path):
                exported[tname] = {"path": out_path, "rows": -1, "skipped": True}
            else:
                dr = compute_interstory_drift(
                    reader,
                    cfg.stories,
                    stage=stage_id,
                    t_min=cfg.t_min,
                    t_max=cfg.t_max,
                    stride=cfg.stride,
                    workers=part_workers,
                )
                n_steps, n_stories = dr.drifts.shape
                n_total = n_steps * n_stories
                step_idx = np.arange(n_steps, dtype=np.int32)
                cols = _meta_cols(n_total)
                cols["step"] = np.repeat(step_idx, n_stories)
                cols["time"] = np.repeat(dr.times.astype(np.float64), n_stories)
                cols["story"] = np.tile(np.asarray(dr.story_names, dtype=object), n_steps)
                cols["drift"] = dr.drifts.reshape(n_total)
                nrows = _write_table_parquet(
                    cols,
                    out_path,
                    compression=cfg.compression,
                    compression_level=cfg.compression_level,
                    float_dtype=cfg.float_dtype,
                )
                exported[tname] = {"path": out_path, "rows": nrows, "stories": list(dr.story_names)}

        # 4. Precomputed base shear
        if cfg.base_nodes:
            tname = "base_shear"
            out_path = _target_path(tname)
            if skip_existing and os.path.isfile(out_path):
                exported[tname] = {"path": out_path, "rows": -1, "skipped": True}
            else:
                times, vbase = compute_base_shear(
                    reader,
                    cfg.base_nodes,
                    component=cfg.base_shear_component,
                    stage=stage_id,
                    include_inertia=cfg.base_shear_include_inertia,
                    t_min=cfg.t_min,
                    t_max=cfg.t_max,
                    stride=cfg.stride,
                    workers=part_workers,
                )
                n_steps = len(times)
                cols = _meta_cols(n_steps)
                cols["step"] = np.arange(n_steps, dtype=np.int32)
                cols["time"] = times.astype(np.float64)
                cols["base_shear"] = vbase
                nrows = _write_table_parquet(
                    cols,
                    out_path,
                    compression=cfg.compression,
                    compression_level=cfg.compression_level,
                    float_dtype=cfg.float_dtype,
                )
                exported[tname] = {"path": out_path, "rows": nrows}

        summary = {
            "record_id": rec_str,
            "im": im,
            "level_index": level_index,
            "set_name": set_name,
            "stage": stage_id,
            "source_files": list(reader.files),
            "float_dtype": cfg.float_dtype,
            "compression": cfg.compression,
            "tables": exported,
            "created_utc": datetime.datetime.now(datetime.timezone.utc).isoformat(),
        }

    if not partitioned_layout:
        meta_path = os.path.join(out_dir, "metadata.json")
        with open(meta_path, "w", encoding="utf-8") as fh:
            json.dump(summary, fh, indent=2)

    return summary


def _export_suite_run_worker(
    args: Tuple[MPCOExportRun, str, MPCOExportSpec, bool],
) -> Dict[str, Any]:
    """Top-level picklable worker for parallel multi-record suite Parquet ETL."""
    run, out_dir, spec, skip_existing = args
    run_spec = spec
    if run.stage is not None and run.stage != spec.stage:
        from dataclasses import replace

        run_spec = replace(spec, stage=run.stage)
    return export_mpco_to_parquet(
        run.mpco_path,
        out_dir,
        run_spec,
        record_id=run.record_id,
        im=run.im,
        level_index=run.level_index,
        set_name=run.set_name,
        part_workers=1,
        partitioned_layout=True,
        skip_existing=skip_existing,
    )


def discover_suite_runs(
    suite_dir: str,
    mpco_filename: str = "model.mpco",
) -> List[MPCOExportRun]:
    """Build a list of :class:`MPCOExportRun` descriptors from an existing ``runs.json`` suite."""
    manifest_path = os.path.join(suite_dir, "runs.json")
    if not os.path.isfile(manifest_path):
        raise FileNotFoundError(f"Suite manifest not found: '{manifest_path}'")
    with open(manifest_path, "r", encoding="utf-8") as fh:
        data = json.load(fh)

    runs_raw = data.get("runs", [])
    runs: List[MPCOExportRun] = []
    for idx, entry in enumerate(runs_raw):
        subdir = entry.get("subdir", "")
        mpco_base = os.path.join(suite_dir, subdir, mpco_filename)
        rec_raw = entry.get("record_id", idx)
        lvl = entry.get("level_index")
        # Guarantee unique string record_id across (record, level) pairs
        if lvl is not None and subdir:
            rec_id = str(subdir).replace("\\", "/")
        else:
            rec_id = str(rec_raw)
        runs.append(
            MPCOExportRun(
                mpco_path=mpco_base,
                record_id=rec_id,
                im=float(entry["im"]) if entry.get("im") is not None else None,
                level_index=int(lvl) if lvl is not None else None,
                set_name=str(entry.get("set_name", "")),
            )
        )
    return runs


def export_suite_to_parquet(
    runs: Sequence[MPCOExportRun],
    out_dir: str,
    spec: Optional[MPCOExportSpec] = None,
    *,
    workers: Union[int, str] = "auto",
    skip_existing: bool = False,
) -> Dict[str, Any]:
    """Convert an entire multi-record HPC suite (IDA/MSA/NLTH) to partitioned Parquet in parallel.

    Each run writes lock-free to ``<out_dir>/<table>/rec_<record_id>.parquet``,
    so 10-500+ earthquake analyses convert linearly across CPU cores and can
    immediately be scanned as one unified LazyFrame via :class:`MPCOParquetAnalytics`.
    """
    if not runs:
        raise ValueError("runs must be a non-empty sequence of MPCOExportRun.")
    cfg = spec if spec is not None else MPCOExportSpec()
    os.makedirs(out_dir, exist_ok=True)

    n_workers = _resolve_workers(workers, len(runs))
    tasks = [(r, out_dir, cfg, skip_existing) for r in runs]
    results: List[Dict[str, Any]] = []

    if n_workers > 1 and len(runs) > 1:
        with concurrent.futures.ProcessPoolExecutor(
            max_workers=n_workers,
            mp_context=multiprocessing.get_context("spawn"),
        ) as ex:
            results = list(ex.map(_export_suite_run_worker, tasks))
    else:
        for t in tasks:
            results.append(_export_suite_run_worker(t))

    table_names = sorted({t for r in results for t in r.get("tables", {}).keys()})
    manifest = {
        "n_runs": len(results),
        "tables": table_names,
        "float_dtype": cfg.float_dtype,
        "compression": cfg.compression,
        "created_utc": datetime.datetime.now(datetime.timezone.utc).isoformat(),
        "runs": [
            {
                "record_id": r["record_id"],
                "im": r["im"],
                "level_index": r["level_index"],
                "set_name": r["set_name"],
                "stage": r["stage"],
                "source_files": r["source_files"],
            }
            for r in results
        ],
    }
    manifest_path = os.path.join(out_dir, "suite_parquet_manifest.json")
    with open(manifest_path, "w", encoding="utf-8") as fh:
        json.dump(manifest, fh, indent=2)
    return manifest


# ---------------------------------------------------------------------------
# Level-2 Polars (Rust) Lazy Analytics Expressions
# ---------------------------------------------------------------------------

def scan_mpco_parquet(parquet_dir: str, table_name: str) -> Any:
    """Return a Polars ``LazyFrame`` scanning a single or multi-record Parquet table.

    Resolves both ``<parquet_dir>/<table_name>.parquet`` (single run) and
    ``<parquet_dir>/<table_name>/*.parquet`` (multi-record suite).
    """
    pl = _require_polars()
    single = os.path.join(parquet_dir, f"{table_name}.parquet")
    if os.path.isfile(single):
        return pl.scan_parquet(single)
    subdir = os.path.join(parquet_dir, table_name)
    if os.path.isdir(subdir):
        files = sorted(glob.glob(os.path.join(subdir, "*.parquet")))
        if files:
            return pl.scan_parquet(files)
    raise FileNotFoundError(
        f"Parquet table '{table_name}' not found under '{parquet_dir}'. "
        f"Expected '{single}' or '{subdir}/*.parquet'."
    )


def compute_drifts_polars(
    nodal_lf: Any,
    stories: Sequence[Any],
    *,
    component_prefix: str = "c",
    group_cols: Sequence[str] = ("record_id", "im", "level_index", "stage"),
) -> Any:
    """Compute inter-story drifts lazily across ALL records using pure Polars (Rust) expressions.

    Parameters
    ----------
    nodal_lf : polars.LazyFrame or polars.DataFrame
        Nodal displacement table containing ``node``, ``step``, ``time``, and
        component columns (``c0``, ``c1``, ...).
    stories : sequence of StoryDriftDef / dict / tuple
        Story definitions.
    group_cols : sequence of str
        Metadata columns present in *nodal_lf* to preserve and join on.
    """
    pl = _require_polars()
    if not stories:
        raise ValueError("stories must be non-empty.")

    lf = nodal_lf.lazy() if isinstance(nodal_lf, pl.DataFrame) else nodal_lf
    schema_cols = set(lf.collect_schema().names())
    active_groups = [c for c in group_cols if c in schema_cols]
    join_keys = active_groups + ["step", "time"]

    specs = [_normalize_story_spec(s) for s in stories]
    needed_nodes = sorted({n for _, bot, top, _, _ in specs for n in (bot, top)})
    needed_comps = sorted({comp for _, _, _, _, comp in specs})
    comp_cols = [f"{component_prefix}{c}" for c in needed_comps]

    # Projection + predicate pushdown directly into Parquet row groups
    base_lf = lf.filter(pl.col("node").is_in(needed_nodes)).select(
        join_keys + ["node"] + comp_cols
    )

    story_frames = []
    for name, bot, top, height, comp in specs:
        ccol = f"{component_prefix}{comp}"
        top_lf = base_lf.filter(pl.col("node") == top).select(
            join_keys + [pl.col(ccol).alias("_u_top")]
        )
        bot_lf = base_lf.filter(pl.col("node") == bot).select(
            join_keys + [pl.col(ccol).alias("_u_bot")]
        )
        joined = top_lf.join(bot_lf, on=join_keys, how="inner", validate="1:1").select(
            join_keys
            + [
                pl.lit(name).alias("story"),
                ((pl.col("_u_top") - pl.col("_u_bot")) / float(height)).alias("drift"),
            ]
        )
        story_frames.append(joined)

    return pl.concat(story_frames, how="vertical")


def compute_hysteretic_energy_polars(
    lf: Any,
    force_col: str,
    disp_col: str,
    *,
    group_cols: Sequence[str] = ("record_id", "stage", "element"),
    step_col: str = "step",
    time_col: str = "time",
    out_col: str = "hysteretic_energy",
    inc_col: str = "dE",
) -> Any:
    """Compute trapezoidal hysteretic energy :math:`E_h(t) = \\int F\\,du` in pure Polars (Rust).

    Explicitly sorts by ``(*group_cols, step_col, time_col)`` before window lags
    and chains ``with_columns`` contexts so ``cum_sum`` sees the freshly computed
    ``dE`` column. Only the initial step (where lag is null) contributes ``0.0``;
    any real ``NaN`` in ``force_col`` or ``disp_col`` is preserved rather than
    silently masked.
    """
    pl = _require_polars()
    lazy = lf.lazy() if isinstance(lf, pl.DataFrame) else lf
    schema_cols = set(lazy.collect_schema().names())
    active_groups = [c for c in group_cols if c in schema_cols]
    sort_cols = active_groups + [c for c in (step_col, time_col) if c in schema_cols]

    sorted_lf = lazy.sort(sort_cols) if sort_cols else lazy

    if active_groups:
        f_prev = pl.col(force_col).shift(1).over(active_groups)
        u_prev = pl.col(disp_col).shift(1).over(active_groups)
        de_expr = (0.5 * (pl.col(force_col) + f_prev) * (pl.col(disp_col) - u_prev)).fill_null(0.0)
        cum_expr = pl.col(inc_col).cum_sum().over(active_groups)
    else:
        f_prev = pl.col(force_col).shift(1)
        u_prev = pl.col(disp_col).shift(1)
        de_expr = (0.5 * (pl.col(force_col) + f_prev) * (pl.col(disp_col) - u_prev)).fill_null(0.0)
        cum_expr = pl.col(inc_col).cum_sum()

    # Two chained with_columns contexts (Polars evaluates expressions in one
    # with_columns against the same input schema).
    return (
        sorted_lf.with_columns(de_expr.alias(inc_col))
        .with_columns(cum_expr.alias(out_col))
    )


def join_and_compute_hysteretic_energy_polars(
    force_lf: Any,
    disp_lf: Any,
    *,
    force_col: str = "c0",
    disp_col: str = "c0",
    id_col: str = "element",
    group_cols: Sequence[str] = ("record_id", "im", "level_index", "stage"),
    step_col: str = "step",
    time_col: str = "time",
    out_col: str = "hysteretic_energy",
) -> Any:
    """Join separate force and deformation/displacement LazyFrames and compute hysteretic energy.

    Ideal when force is stored in ``elem_force`` (or ``base_shear``) and
    deformation/displacement is stored in ``elem_deformation`` (or ``nodal_DISPLACEMENT``).
    """
    pl = _require_polars()
    flf = force_lf.lazy() if isinstance(force_lf, pl.DataFrame) else force_lf
    dlf = disp_lf.lazy() if isinstance(disp_lf, pl.DataFrame) else disp_lf

    f_schema = set(flf.collect_schema().names())
    d_schema = set(dlf.collect_schema().names())
    common_groups = [c for c in group_cols if c in f_schema and c in d_schema]
    join_keys = list(common_groups) + [c for c in (step_col, time_col) if c in f_schema and c in d_schema]
    if id_col and id_col in f_schema and id_col in d_schema:
        join_keys.append(id_col)

    joined = flf.select(join_keys + [pl.col(force_col).alias("_force")]).join(
        dlf.select(join_keys + [pl.col(disp_col).alias("_disp")]),
        on=join_keys,
        how="inner",
        validate="1:1",
    )

    energy_groups = [c for c in ("record_id", "stage", id_col) if c in join_keys]
    return compute_hysteretic_energy_polars(
        joined,
        force_col="_force",
        disp_col="_disp",
        group_cols=energy_groups,
        step_col=step_col,
        time_col=time_col,
        out_col=out_col,
    )


def compute_envelopes_polars(
    lf: Any,
    value_cols: Union[str, Sequence[str]],
    *,
    group_cols: Sequence[str] = ("record_id", "im", "level_index", "stage"),
    time_col: str = "time",
    step_col: str = "step",
) -> Any:
    """Compute vectorized peak/residual envelopes in Polars (Rust) with non-finite auditing.

    For each column *col* in *value_cols*, computes:
    * ``{col}_max``, ``{col}_min``, ``{col}_abs_max``
    * ``{col}_residual`` (value at last step/time)
    * ``{col}_t_at_abs_max`` (time of peak absolute value, if *time_col* exists)
    * ``{col}_n_nonfinite`` (count of NaN/Inf/null observations)
    * ``n_steps`` (total rows in group)
    """
    pl = _require_polars()
    lazy = lf.lazy() if isinstance(lf, pl.DataFrame) else lf
    schema_cols = set(lazy.collect_schema().names())
    cols = [value_cols] if isinstance(value_cols, str) else list(value_cols)
    active_groups = [c for c in group_cols if c in schema_cols]
    sort_cols = active_groups + [c for c in (step_col, time_col) if c in schema_cols]

    sorted_lf = lazy.sort(sort_cols) if sort_cols else lazy

    aggs = [pl.len().alias("n_steps")]
    for col in cols:
        c = pl.col(col)
        finite_c = pl.when(c.is_finite()).then(c).otherwise(None)
        nonfinite_mask = c.is_finite().fill_null(False).not_()
        aggs.extend([
            finite_c.max().alias(f"{col}_max"),
            finite_c.min().alias(f"{col}_min"),
            finite_c.abs().max().alias(f"{col}_abs_max"),
            c.last().alias(f"{col}_residual"),
            nonfinite_mask.sum().alias(f"{col}_n_nonfinite"),
        ])
        if time_col in schema_cols:
            aggs.append(
                pl.when(finite_c.count() > 0)
                .then(
                    pl.col(time_col)
                    .sort_by(finite_c.abs(), nulls_last=False)
                    .last()
                )
                .otherwise(None)
                .alias(f"{col}_t_at_abs_max")
            )

    if active_groups:
        return sorted_lf.group_by(active_groups, maintain_order=True).agg(aggs)
    return sorted_lf.select(aggs)


def compute_ida_summary_polars(
    envelope_lf: Any,
    edp_col: str,
    *,
    im_col: str = "im",
    collapse_limit: Optional[float] = None,
    group_cols: Sequence[str] = (),
) -> Any:
    """Compute IDA/MSA per-IM statistical summary across earthquake records in Polars.

    Returns a LazyFrame sorted by ``(*group_cols, im_col)`` containing:
    ``n_records``, ``median``, ``p16``, ``p84``, ``mean``, ``std`` (``ddof=1``),
    ``min``, ``max``, plus ``n_collapse`` and ``p_collapse`` when
    ``collapse_limit`` is supplied.
    """
    pl = _require_polars()
    lazy = envelope_lf.lazy() if isinstance(envelope_lf, pl.DataFrame) else envelope_lf
    gcols = list(group_cols) + [im_col]
    c = pl.col(edp_col)
    finite_c = pl.when(c.is_finite()).then(c).otherwise(None)

    aggs = [
        pl.len().alias("n_records"),
        finite_c.median().alias("median"),
        finite_c.quantile(0.16, interpolation="linear").alias("p16"),
        finite_c.quantile(0.84, interpolation="linear").alias("p84"),
        finite_c.mean().alias("mean"),
        finite_c.std(ddof=1).alias("std"),
        finite_c.min().alias("min"),
        finite_c.max().alias("max"),
    ]
    if collapse_limit is not None:
        lim = float(collapse_limit)
        is_col = c.is_finite().fill_null(False).not_() | (c.abs() >= lim)
        aggs.extend([
            is_col.sum().alias("n_collapse"),
            is_col.mean().alias("p_collapse"),
        ])

    return lazy.group_by(gcols).agg(aggs).sort(gcols)


# ---------------------------------------------------------------------------
# High-level Polars Analytics Facade
# ---------------------------------------------------------------------------

class MPCOParquetAnalytics:
    """High-level Polars (Rust) analytics interface over exported MPCO Parquet directories.

    Example
    -------
    .. code-block:: python

        ana = MPCOParquetAnalytics("parquet_suite")
        print("Tables:", ana.tables())

        # Compute drifts lazily across 100+ records in parallel Rust
        drifts_env = ana.drift_envelopes(stories=stories)
        ida_stats = ana.ida_summary(drifts_env, edp_col="drift_abs_max", collapse_limit=0.04)
        print(ida_stats)
    """

    def __init__(self, parquet_dir: str) -> None:
        _require_polars()
        if not os.path.isdir(parquet_dir):
            raise FileNotFoundError(f"Parquet directory not found: '{parquet_dir}'")
        self.parquet_dir = parquet_dir

    def tables(self) -> List[str]:
        """List available Parquet table names in ``self.parquet_dir``."""
        found = set()
        for entry in os.listdir(self.parquet_dir):
            full = os.path.join(self.parquet_dir, entry)
            if entry.endswith(".parquet") and os.path.isfile(full):
                found.add(entry[:-8])
            elif os.path.isdir(full) and glob.glob(os.path.join(full, "*.parquet")):
                found.add(entry)
        return sorted(found)

    def scan(self, table_name: str) -> Any:
        """Return a Polars ``LazyFrame`` for *table_name*."""
        return scan_mpco_parquet(self.parquet_dir, table_name)

    def drifts(
        self,
        stories: Optional[Sequence[Any]] = None,
        *,
        nodal_table: str = "nodal_DISPLACEMENT",
        record_ids: Optional[Sequence[str]] = None,
        t_min: Optional[float] = None,
        t_max: Optional[float] = None,
        streaming: bool = True,
    ) -> Any:
        """Return a Polars ``DataFrame`` of inter-story drifts.

        Uses the precomputed ``drifts`` table if ``stories is None`` and ``drifts``
        exists; otherwise computes drifts lazily from *nodal_table*.
        """
        pl = _require_polars()
        if stories is None and "drifts" in self.tables():
            lf = self.scan("drifts")
        else:
            if not stories:
                raise ValueError(
                    "No precomputed 'drifts' table found; provide stories=[...]."
                )
            lf = compute_drifts_polars(self.scan(nodal_table), stories)

        if record_ids is not None:
            lf = lf.filter(pl.col("record_id").is_in([str(r) for r in record_ids]))
        if t_min is not None:
            lf = lf.filter(pl.col("time") >= float(t_min))
        if t_max is not None:
            lf = lf.filter(pl.col("time") <= float(t_max))
        return collect_lazy(lf, streaming=streaming)

    def drift_envelopes(
        self,
        stories: Optional[Sequence[Any]] = None,
        *,
        nodal_table: str = "nodal_DISPLACEMENT",
        streaming: bool = True,
    ) -> Any:
        """Return per-(record, story) peak & residual drift envelopes as a Polars DataFrame."""
        if stories is None and "drifts" in self.tables():
            lf = self.scan("drifts")
        else:
            if not stories:
                raise ValueError("Provide stories=[...] or export a precomputed 'drifts' table.")
            lf = compute_drifts_polars(self.scan(nodal_table), stories)
        env_lf = compute_envelopes_polars(
            lf,
            value_cols="drift",
            group_cols=("record_id", "im", "level_index", "stage", "story"),
        )
        return collect_lazy(env_lf, streaming=streaming)

    def hysteretic_energy(
        self,
        *,
        force_table: str = "elem_force",
        disp_table: str = "elem_deformation",
        force_col: str = "c0",
        disp_col: str = "c0",
        id_col: str = "element",
        summary_only: bool = False,
        streaming: bool = True,
    ) -> Any:
        """Join force & deformation Parquet tables and compute hysteretic energy in Polars."""
        lf = join_and_compute_hysteretic_energy_polars(
            self.scan(force_table),
            self.scan(disp_table),
            force_col=force_col,
            disp_col=disp_col,
            id_col=id_col,
        )
        if summary_only:
            gcols = [c for c in ("record_id", "im", "level_index", "stage", id_col) if c]
            lf = compute_envelopes_polars(lf, value_cols="hysteretic_energy", group_cols=gcols)
        return collect_lazy(lf, streaming=streaming)

    def ida_summary(
        self,
        envelope_df: Any,
        edp_col: str = "drift_abs_max",
        *,
        im_col: str = "im",
        collapse_limit: Optional[float] = None,
        group_cols: Sequence[str] = (),
        streaming: bool = True,
    ) -> Any:
        """Compute per-IM IDA/MSA statistical summary (median, p16, p84, p_collapse)."""
        lf = compute_ida_summary_polars(
            envelope_df,
            edp_col=edp_col,
            im_col=im_col,
            collapse_limit=collapse_limit,
            group_cols=group_cols,
        )
        return collect_lazy(lf, streaming=streaming)


# ---------------------------------------------------------------------------
# Command-Line Interface (`stko-mpco-export`) for SLURM / HPC post-processing
# ---------------------------------------------------------------------------

def _parse_int_list(raw: Optional[str]) -> Optional[List[int]]:
    if not raw:
        return None
    out: List[int] = []
    for part in raw.split(","):
        p = part.strip()
        if not p:
            continue
        if "-" in p and not p.startswith("-"):
            a, b = p.split("-", 1)
            out.extend(range(int(a), int(b) + 1))
        else:
            out.append(int(p))
    return out


def cli_export(argv: Optional[Sequence[str]] = None) -> int:
    """CLI entry point ``stko-mpco-export`` for fast HPC ``MPCO -> Parquet`` conversion."""
    parser = argparse.ArgumentParser(
        prog="stko-mpco-export",
        description=(
            "Fast parallel MPCO (HDF5) -> Apache Parquet converter for Polars (Rust) "
            "post-processing of single runs or multi-record IDA/MSA suites."
        ),
    )
    src = parser.add_mutually_exclusive_group(required=True)
    src.add_argument("--input", help="Single or multi-partition .mpco file/base path.")
    src.add_argument(
        "--suite-dir",
        help="Suite directory containing runs.json (from SuiteManifest / STKOEdpMonitor).",
    )
    parser.add_argument(
        "--mpco-name",
        default="model.mpco",
        help="MPCO filename/base inside each run subdir (used with --suite-dir).",
    )
    parser.add_argument("--out", required=True, help="Output Parquet directory.")
    parser.add_argument(
        "--nodal",
        default="displacement",
        help="Comma-separated nodal results (empty string to skip). Default: displacement",
    )
    parser.add_argument(
        "--nodes",
        default=None,
        help="Comma-separated node tags or ranges (e.g. '1,2,10-20'). Omit for all nodes.",
    )
    parser.add_argument(
        "--elem-results",
        default="",
        help="Comma-separated element results (e.g. 'force,deformation').",
    )
    parser.add_argument(
        "--elements",
        default=None,
        help="Comma-separated element tags or ranges (e.g. '1-50'). Omit for all elements.",
    )
    parser.add_argument(
        "--stories-json",
        default=None,
        help="Path to JSON file with story list [{'name','bot_node','top_node','height','dof'}].",
    )
    parser.add_argument(
        "--base-nodes",
        default=None,
        help="Comma-separated base support node tags for precomputed base shear.",
    )
    parser.add_argument("--base-comp", type=int, default=0, help="0-based base shear component.")
    parser.add_argument("--stage", type=int, default=None, help="MODEL_STAGE[k] index (default: last).")
    parser.add_argument("--t-min", type=float, default=None, help="Minimum time filter.")
    parser.add_argument("--t-max", type=float, default=None, help="Maximum time filter.")
    parser.add_argument("--stride", type=int, default=1, help="Export every stride-th step.")
    parser.add_argument("--float32", action="store_true", help="Store response values as float32 (~2x smaller).")
    parser.add_argument("--compression", default="zstd", help="Parquet compression codec (default: zstd).")
    parser.add_argument("--workers", default="auto", help="Parallel worker count or 'auto'.")
    parser.add_argument("--record-id", default="run_0", help="Record ID label for --input mode.")
    parser.add_argument("--im", type=float, default=None, help="Optional IM value for --input mode.")
    parser.add_argument("--skip-existing", action="store_true", help="Skip already-exported Parquet files.")

    ns = parser.parse_args(argv)
    nodal_list = [s.strip() for s in ns.nodal.split(",") if s.strip()]
    elem_list = [s.strip() for s in ns.elem_results.split(",") if s.strip()]
    stories = None
    if ns.stories_json:
        with open(ns.stories_json, "r", encoding="utf-8") as fh:
            stories = json.load(fh)

    spec = MPCOExportSpec(
        nodal_results=nodal_list,
        node_tags=_parse_int_list(ns.nodes),
        element_results=elem_list,
        element_tags=_parse_int_list(ns.elements),
        stories=stories,
        base_nodes=_parse_int_list(ns.base_nodes),
        base_shear_component=ns.base_comp,
        stage=ns.stage,
        t_min=ns.t_min,
        t_max=ns.t_max,
        stride=ns.stride,
        float_dtype="float32" if ns.float32 else "float64",
        compression=ns.compression,
    )
    workers: Union[int, str] = ns.workers if ns.workers == "auto" else int(ns.workers)

    if ns.input:
        summary = export_mpco_to_parquet(
            ns.input,
            ns.out,
            spec,
            record_id=ns.record_id,
            im=ns.im,
            part_workers=workers,
            skip_existing=ns.skip_existing,
        )
        print(json.dumps(summary, indent=2))
    else:
        runs = discover_suite_runs(ns.suite_dir, mpco_filename=ns.mpco_name)
        manifest = export_suite_to_parquet(
            runs,
            ns.out,
            spec,
            workers=workers,
            skip_existing=ns.skip_existing,
        )
        print(
            f"Exported {manifest['n_runs']} runs -> {ns.out} "
            f"(tables: {', '.join(manifest['tables'])})"
        )
    return 0


if __name__ == "__main__":  # pragma: no cover
    sys.exit(cli_export())
