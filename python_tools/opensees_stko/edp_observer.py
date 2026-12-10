"""
edp_observer.py
===============
Pure-Python OpenSeesPy / OpenSeesPy-MP runtime EDP observer, suite manifest
builder, and headless aggregator/plotter for automated **Code**, **IDA**, and
**MSA** nonlinear time-history (NLTH) suites.

Writes ``.edp`` and ``runs.json`` files **100% compatible** with the integrated
ASDEA ``STKOEdpMonitor`` (:mod:`opensees_stko.edp_monitor`).

Typical HPC workflow (Supek / Padobran)
---------------------------------------
1. Before submitting the PBS/SLURM job array, create the suite manifest:

   .. code-block:: python

       manifest = SuiteManifest(suite_root, method="ida")
       for rid, rec_name in enumerate(records):
           for li, im in enumerate([0.2, 0.4, 0.6, 0.8, 1.0]):
               manifest.add_run(
                   subdir=f"r{rid:02d}_L{li:02d}",
                   im=im,
                   record_id=rid,
                   level_index=li,
                   set_name=rec_name,
               )
       manifest.save()

2. Inside each worker job (serial or MPI OpenSeesPy-MP), attach :class:`EdpObserver`
   to :class:`~opensees_stko.adaptive.AdaptiveTransient`:

   .. code-block:: python

       obs = EdpObserver(
           ops,
           run_dir=run_dir,
           t_end=total_duration,
           stories=[StoryDriftDef("S1", bot_node=1, top_node=2, height=3.5, dof=1)],
           pfa_nodes=[2, 3],
           pfa_dof=1,
           ground_accel_fn=lambda t: ops.getLoadFactor(1),
           base_nodes=[1],
           base_dof=1,
       )
       solver.add_hook(on_after=obs)
       solver.run()
       obs.flush(force=True)

3. During or after the suite runs:
   * Headless (on HPC): ``summary = aggregate_suite(suite_root, edp="IDR", collapse_drift=0.10)``
     or CLI ``stko-edp-aggregate <suite_root> --edp IDR --collapse-drift 0.10 --plot out.png``.
   * Desktop GUI: ``python -m opensees_stko.edp_monitor <suite_root>``.
"""

from __future__ import annotations

import argparse
import json
import os
import tempfile
from dataclasses import dataclass
from typing import Any, Callable, Dict, List, Optional, Sequence, Tuple

from .edp_monitor.nlth_edp_aggregate import (
    aggregate,
    aggregate_dir,
    load_manifest,
    read_edp_records,
)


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


def _atomic_write_json(path: str, payload: Dict[str, Any]) -> None:
    """Atomically replace *path* so a live STKOEdpMonitor never reads a half-written JSON."""
    parent = os.path.dirname(os.path.abspath(path))
    os.makedirs(parent, exist_ok=True)
    fd, tmp_path = tempfile.mkstemp(prefix=".edp_", suffix=".tmp", dir=parent)
    try:
        with os.fdopen(fd, "w", encoding="utf-8") as fh:
            json.dump(payload, fh, indent=2, sort_keys=True)
            fh.write("\n")
        os.replace(tmp_path, path)
    except Exception:
        try:
            os.remove(tmp_path)
        except OSError:
            pass
        raise


@dataclass(frozen=True)
class StoryDriftDef:
    """Definition of one inter-story drift ratio: ``|u(top, dof) - u(bot, dof)| / height``."""

    name: str
    bot_node: int
    top_node: int
    height: float
    dof: int = 1


class EdpObserver:
    """Runtime scalar EDP observer compatible with ``STKOEdpMonitor``.

    Tracks peak absolute values across the analysis and atomically writes
    ``<run_dir>/<filename>`` (default ``edps.edp``) every ``flush_every`` steps:

    .. code-block:: json

        {
          "edps": {"IDR": 0.0142, "PFA": 6.81, "BaseShear": 412.5},
          "t_last": 30.0,
          "t_end": 30.0
        }

    Works cleanly in both serial OpenSeesPy and MPI OpenSeesPy-MP (gathers
    nodal values across partitions so boundary/distributed nodes are handled
    accurately and only rank 0 writes the ``.edp`` file).
    """

    def __init__(
        self,
        ops: Any,
        run_dir: str,
        t_end: float,
        *,
        filename: str = "edps.edp",
        stories: Sequence[StoryDriftDef] = (),
        store_per_story_idr: bool = False,
        roof_drift: Optional[StoryDriftDef] = None,
        pfa_nodes: Sequence[int] = (),
        pfa_dof: int = 1,
        ground_accel_fn: Optional[Callable[[float], float]] = None,
        pfv_nodes: Sequence[int] = (),
        pfv_dof: int = 1,
        base_nodes: Sequence[int] = (),
        base_dof: int = 1,
        custom_edps: Optional[Dict[str, Callable[[Any, Any], float]]] = None,
        flush_every: int = 10,
    ) -> None:
        self.ops = ops
        self.run_dir = run_dir
        self.t_end = float(t_end)
        self.filename = filename if filename.endswith(".edp") else f"{filename}.edp"
        self.filepath = os.path.join(self.run_dir, self.filename)
        self.stories = list(stories)
        self.store_per_story_idr = bool(store_per_story_idr)
        self.roof_drift = roof_drift
        self.pfa_nodes = [int(n) for n in pfa_nodes]
        self.pfa_dof = int(pfa_dof)
        self.ground_accel_fn = ground_accel_fn
        self.pfv_nodes = [int(n) for n in pfv_nodes]
        self.pfv_dof = int(pfv_dof)
        self.base_nodes = [int(n) for n in base_nodes]
        self.base_dof = int(base_dof)
        self.custom_edps = dict(custom_edps or {})
        self.flush_every = max(1, int(flush_every))

        self.comm, self.pid, self.np = _try_mpi_comm(ops)
        self._local_nodes = set(int(n) for n in ops.getNodeTags())

        self.edps: Dict[str, float] = {}
        self.t_last: float = 0.0
        self._step_count: int = 0

    def _get_nodal_scalar(self, getter_name: str, node: int, dof: int, reduce_op: str = "avg") -> float:
        """Fetch nodal scalar across MPI partitions (``avg`` for kinematics, ``sum`` for reactions)."""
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
        if reduce_op == "sum":
            return total_val
        total_cnt = int(self.comm.allreduce(local_cnt, op=MPI.SUM))
        return total_val / float(total_cnt) if total_cnt > 0 else 0.0

    def _update_peak(self, name: str, value: float) -> None:
        v = abs(float(value))
        prev = self.edps.get(name)
        if prev is None or v > prev:
            self.edps[name] = v

    def update(self, state: Any = None, time_val: Optional[float] = None) -> Dict[str, float]:
        """Sample all configured EDPs at the current converged step."""
        if time_val is not None:
            t_now = float(time_val)
        elif state is not None and hasattr(state, "time"):
            t_now = float(state.time)
        else:
            t_now = float(self.ops.getTime())
        self.t_last = max(self.t_last, t_now)

        # 1. Inter-story drift ratio (IDR)
        if self.stories:
            max_idr = 0.0
            for s in self.stories:
                u_bot = self._get_nodal_scalar("nodeDisp", s.bot_node, s.dof, "avg")
                u_top = self._get_nodal_scalar("nodeDisp", s.top_node, s.dof, "avg")
                idr = abs(u_top - u_bot) / abs(s.height)
                max_idr = max(max_idr, idr)
                if self.store_per_story_idr:
                    self._update_peak(f"IDR_{s.name}", idr)
            self._update_peak("IDR", max_idr)

        # 2. Roof drift ratio (RDR)
        if self.roof_drift is not None:
            rd = self.roof_drift
            u_bot = self._get_nodal_scalar("nodeDisp", rd.bot_node, rd.dof, "avg")
            u_top = self._get_nodal_scalar("nodeDisp", rd.top_node, rd.dof, "avg")
            self._update_peak("RDR", abs(u_top - u_bot) / abs(rd.height))

        # 3. Peak floor acceleration (PFA) — total accel if ground_accel_fn provided
        if self.pfa_nodes:
            ag = float(self.ground_accel_fn(t_now)) if self.ground_accel_fn is not None else 0.0
            max_a = 0.0
            for n in self.pfa_nodes:
                a_rel = self._get_nodal_scalar("nodeAccel", n, self.pfa_dof, "avg")
                max_a = max(max_a, abs(a_rel + ag))
            self._update_peak("PFA", max_a)

        # 4. Peak floor velocity (PFV)
        if self.pfv_nodes:
            max_v = 0.0
            for n in self.pfv_nodes:
                v = self._get_nodal_scalar("nodeVel", n, self.pfv_dof, "avg")
                max_v = max(max_v, abs(v))
            self._update_peak("PFV", max_v)

        # 5. Base shear (sum of reactions across base nodes and partitions)
        if self.base_nodes:
            try:
                self.ops.reactions()
            except Exception:
                pass
            vb = 0.0
            for n in self.base_nodes:
                vb += self._get_nodal_scalar("nodeReaction", n, self.base_dof, "sum")
            self._update_peak("BaseShear", abs(vb))

        # 6. Custom EDPs
        for name, fn in self.custom_edps.items():
            val = float(fn(self.ops, state))
            self._update_peak(name, val)

        self._step_count += 1
        if self._step_count % self.flush_every == 0:
            self.flush(force=True)

        return dict(self.edps)

    def flush(self, force: bool = True) -> None:
        """Atomically write current EDP record to disk (rank 0 only)."""
        if self.pid != 0 or not force:
            return
        payload = {
            "edps": dict(self.edps),
            "t_last": self.t_last,
            "t_end": self.t_end,
        }
        _atomic_write_json(self.filepath, payload)

    def __call__(self, state: Any) -> int:
        """Hook signature for ``AdaptiveTransient.add_hook(on_after=observer)``."""
        self.update(state=state)
        return 0


class SuiteManifest:
    """Builder for STKOEdpMonitor-compatible ``runs.json`` suite manifests."""

    def __init__(self, suite_root: str, method: str = "ida") -> None:
        if method not in ("code", "ida", "msa"):
            raise ValueError("method must be one of 'code', 'ida', 'msa'")
        self.suite_root = suite_root
        self.method = method
        self.runs: List[Dict[str, Any]] = []

    def add_run(
        self,
        subdir: str,
        *,
        im: float = 1.0,
        record_id: Optional[int] = None,
        level_index: Optional[int] = None,
        set_name: str = "",
        extra: Optional[Dict[str, Any]] = None,
    ) -> Dict[str, Any]:
        entry: Dict[str, Any] = {
            "subdir": subdir,
            "im": float(im),
            "method": self.method,
            "record_id": record_id,
            "level_index": level_index,
            "set_name": set_name,
        }
        if extra:
            entry.update(extra)
        self.runs.append(entry)
        return entry

    def save(self, filename: str = "runs.json") -> str:
        path = os.path.join(self.suite_root, filename)
        _atomic_write_json(path, {"runs": self.runs})
        return path


# ---------------------------------------------------------------------------
# Headless aggregation, text summary, and optional PNG plotting (HPC-ready)
# ---------------------------------------------------------------------------

def aggregate_suite(
    suite_root: str,
    *,
    edp: str = "IDR",
    collapse_drift: float = 0.10,
) -> Dict[str, Any]:
    """Aggregate a suite directory containing ``runs.json`` and ``<run>/*.edp``."""
    return aggregate_dir(suite_root, edp=edp, collapse_drift=collapse_drift)


def format_suite_summary(result: Dict[str, Any]) -> str:
    """Format an :func:`aggregate_suite` dict into a concise human-readable report."""
    lines = [
        f"NLTH Suite Summary (method={result['method']}, driving EDP={result['edp']}, "
        f"collapse_drift={result['collapse_drift']}, n_runs={result['n_runs']})",
        "-" * 78,
        f"{'IM':>10s} | {'N':>4s} | {'Col':>4s} | {'P(col)':>7s} | "
        f"{'p16':>10s} | {'p50':>10s} | {'p84':>10s} | {'mean':>10s}",
        "-" * 78,
    ]
    edp = result["edp"]
    for lv in result.get("levels", []):
        st = lv.get("edp_stats", {}).get(edp)
        if st:
            lines.append(
                f"{lv['im']:10.4g} | {lv['n']:4d} | {lv['n_collapsed']:4d} | "
                f"{lv['collapse_fraction']:7.3f} | {st['p16']:10.4g} | "
                f"{st['p50']:10.4g} | {st['p84']:10.4g} | {st['mean']:10.4g}"
            )
        else:
            lines.append(
                f"{lv['im']:10.4g} | {lv['n']:4d} | {lv['n_collapsed']:4d} | "
                f"{lv['collapse_fraction']:7.3f} | {'--':>10s} | {'--':>10s} | {'--':>10s} | {'--':>10s}"
            )
    frag = result.get("fragility")
    if frag:
        lines.append("-" * 78)
        lines.append(
            f"Lognormal Collapse Fragility (Baker 2015 MLE): "
            f"theta = {frag['theta']:.4g}, beta = {frag['beta']:.4f}"
        )
    for w in result.get("warnings", []):
        lines.append(f"WARNING: {w}")
    return "\n".join(lines)


def plot_suite_summary(
    result: Dict[str, Any],
    output_path: str,
    *,
    dpi: int = 150,
) -> str:
    """Headless matplotlib export (Agg backend) of IDA/MSA curves + collapse fragility."""
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    import math

    edp = result["edp"]
    has_frag = result.get("fragility") is not None
    ncols = 2 if has_frag else 1
    fig, axes = plt.subplots(1, ncols, figsize=(6 * ncols, 5), dpi=dpi)
    ax0 = axes[0] if has_frag else axes

    # Left panel: IDA spaghetti / MSA fractiles
    if result.get("curves"):
        for c in result["curves"]:
            xs = [p[edp] for p in c["points"] if p.get(edp) is not None]
            ys = [p["im"] for p in c["points"] if p.get(edp) is not None]
            if xs:
                ax0.plot(xs, ys, color="0.72", linewidth=0.9, alpha=0.8)

    ims, p16s, p50s, p84s = [], [], [], []
    for lv in result.get("levels", []):
        st = lv.get("edp_stats", {}).get(edp)
        if st:
            ims.append(lv["im"])
            p16s.append(st["p16"])
            p50s.append(st["p50"])
            p84s.append(st["p84"])
    if ims:
        ax0.plot(p16s, ims, "--", color="#1f77b4", label="16%")
        ax0.plot(p50s, ims, "-o", color="#d62728", linewidth=2.0, label="50% (median)")
        ax0.plot(p84s, ims, "--", color="#2ca02c", label="84%")
        ax0.axvline(result["collapse_drift"], color="k", linestyle=":", label="Collapse limit")
    ax0.set_xlabel(edp)
    ax0.set_ylabel("Intensity Measure (IM)")
    ax0.set_title(f"{result['method'].upper()} Summary — {edp}")
    ax0.grid(True, linestyle=":", alpha=0.6)
    ax0.legend(loc="best")

    # Right panel: collapse fragility
    if has_frag:
        ax1 = axes[1]
        frag = result["fragility"]
        theta, beta = frag["theta"], frag["beta"]
        lv_ims = [lv["im"] for lv in result["levels"]]
        lv_pc = [lv["collapse_fraction"] for lv in result["levels"]]
        ax1.scatter(lv_ims, lv_pc, color="#d62728", zorder=4, label="Empirical collapse fraction")
        im_max = max(lv_ims) * 1.25
        grid = [im_max * (i + 1) / 200.0 for i in range(200)]
        cdf = [0.5 * (1.0 + math.erf(math.log(x / theta) / (beta * math.sqrt(2.0)))) for x in grid]
        ax1.plot(grid, cdf, color="#1f77b4", linewidth=2.0,
                 label=f"Lognormal MLE (θ={theta:.3g}, β={beta:.3f})")
        ax1.set_xlabel("Intensity Measure (IM)")
        ax1.set_ylabel("P(Collapse | IM)")
        ax1.set_ylim(-0.02, 1.05)
        ax1.set_title("Collapse Fragility")
        ax1.grid(True, linestyle=":", alpha=0.6)
        ax1.legend(loc="lower right")

    fig.tight_layout()
    parent = os.path.dirname(os.path.abspath(output_path))
    if parent:
        os.makedirs(parent, exist_ok=True)
    fig.savefig(output_path, dpi=dpi)
    plt.close(fig)
    return output_path


def cli_aggregate(argv: Optional[Sequence[str]] = None) -> int:
    """CLI entry point ``stko-edp-aggregate`` for headless HPC post-processing."""
    parser = argparse.ArgumentParser(
        description="Headless Code/IDA/MSA EDP aggregator (STKOEdpMonitor compatible)."
    )
    parser.add_argument("suite_dir", help="Suite directory containing runs.json and <run>/*.edp")
    parser.add_argument("--edp", default="IDR", help="Driving EDP name (default: IDR)")
    parser.add_argument("--collapse-drift", type=float, default=0.10, help="Collapse threshold")
    parser.add_argument("--json-out", default=None, help="Optional path to save aggregated JSON")
    parser.add_argument("--plot", default=None, help="Optional PNG path for IDA/MSA + fragility plot")
    args = parser.parse_args(argv)

    res = aggregate_suite(args.suite_dir, edp=args.edp, collapse_drift=args.collapse_drift)
    print(format_suite_summary(res))
    if args.json_out:
        _atomic_write_json(args.json_out, res)
        print(f"Saved JSON summary to {args.json_out}")
    if args.plot:
        plot_suite_summary(res, args.plot)
        print(f"Saved plot to {args.plot}")
    return 0
