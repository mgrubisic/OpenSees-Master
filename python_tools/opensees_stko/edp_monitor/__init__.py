"""
opensees_stko.edp_monitor
=========================
Integrated ASDEA ``STKOEdpMonitor`` (PyMpc-free) for automated Code-based NLTH,
Incremental Dynamic Analysis (IDA), and Multiple Stripe Analysis (MSA).

Upstream origin: ``ASDEAsoft/external_solvers_STKO/STKOEdpMonitor``.

Pure-Python (headless, HPC-ready — no Qt required):
    * :mod:`.nlth_edp_aggregate` — ``aggregate``, ``aggregate_dir``,
      ``read_edp_records``, ``load_manifest`` (includes Baker 2015 binomial MLE
      lognormal collapse fragility fit).
    * :mod:`.edp_realtime` — ``RealtimeState`` (LIVE / DONE_OK / DONE_COLLAPSE
      classifier for running suites).

Desktop live GUI (requires PySide2 or PySide6 + matplotlib):
    ``python -m opensees_stko.edp_monitor [suite_root_dir]``
"""

from .nlth_edp_aggregate import (
    aggregate,
    aggregate_dir,
    read_edp_records,
    load_manifest,
)
from .edp_realtime import (
    LIVE,
    DONE_OK,
    DONE_COLLAPSE,
    RealtimeState,
)

__all__ = [
    "aggregate",
    "aggregate_dir",
    "read_edp_records",
    "load_manifest",
    "LIVE",
    "DONE_OK",
    "DONE_COLLAPSE",
    "RealtimeState",
]
