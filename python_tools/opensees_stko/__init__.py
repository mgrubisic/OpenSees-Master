"""
opensees_stko
=============
Pure-Python toolkit for OpenSeesPy (workstation & MPI HPC clusters), adapting
and integrating proven STKO (ASDEA) workflows without requiring ``PyMpc``:

1. ``adaptive``        — Adaptive Transient, Cyclic DisplacementControl, and
                         LoadControl solvers with convergence recovery and
                         multi-algorithm fallback.
2. ``energy_balance``  — Incremental OpenSeesPy energy-balance tracker (writes
                         STKO-compatible ``.ebal`` CSV) + pure-Python reader.
3. ``edp_observer``    — Runtime EDP observer & suite manifest builder writing
                         ``.edp`` + ``runs.json`` for automated Code/IDA/MSA
                         NLTH suites, plus headless aggregation & plotting.
4. ``edp_monitor``     — Integrated ASDEA ``STKOEdpMonitor`` (pure aggregator,
                         realtime LIVE/DONE_OK/DONE_COLLAPSE classifier, and
                         optional PySide2/PySide6 live GUI).
5. ``mpco``            — Validated ``MPCORecorder`` builder (with ``-sync`` and
                         MPI partition naming) + pure ``h5py`` ``MPCOReader``.
6. ``monitor``         — STKO-compatible ``.plt`` / ``.stats`` / ``.tim``
                         real-time monitor with MPI partition aggregation
                         (``SUM`` for reactions, ``AVG`` for kinematics).
"""

from .adaptive import (
    AdaptiveConfig,
    AlgorithmSpec,
    AnalysisResult,
    StepState,
    AdaptiveTransient,
    AdaptiveDisplacementControl,
    AdaptiveLoadControl,
    default_algorithm_fallbacks,
)
from .energy_balance import (
    EnergyBalanceData,
    EnergyBalanceTracker,
    is_energy_balance_file,
    find_energy_balance_files,
)
from .edp_observer import (
    StoryDriftDef,
    EdpObserver,
    SuiteManifest,
    aggregate_suite,
    format_suite_summary,
    plot_suite_summary,
)
from .mpco import (
    STANDARD_NODAL_RESULTS,
    ASDEA_ONLY_NODAL_RESULTS,
    ALL_NODAL_RESULTS,
    BUILTIN_ELEMENT_RESULTS,
    MPCORecorderConfig,
    add_mpco_recorder,
    MPCOReader,
)
from .monitor import (
    MonitorAxis,
    PlotMonitor,
    StatisticsMonitor,
    TimingMonitor,
    MonitorManager,
)
from .safe_ops import (
    SafeModel,
    SafeModelError,
)

__all__ = [
    # adaptive
    "AdaptiveConfig",
    "AlgorithmSpec",
    "AnalysisResult",
    "StepState",
    "AdaptiveTransient",
    "AdaptiveDisplacementControl",
    "AdaptiveLoadControl",
    "default_algorithm_fallbacks",
    # energy balance
    "EnergyBalanceData",
    "EnergyBalanceTracker",
    "is_energy_balance_file",
    "find_energy_balance_files",
    # edp observer & aggregation
    "StoryDriftDef",
    "EdpObserver",
    "SuiteManifest",
    "aggregate_suite",
    "format_suite_summary",
    "plot_suite_summary",
    # mpco
    "STANDARD_NODAL_RESULTS",
    "ASDEA_ONLY_NODAL_RESULTS",
    "ALL_NODAL_RESULTS",
    "BUILTIN_ELEMENT_RESULTS",
    "MPCORecorderConfig",
    "add_mpco_recorder",
    "MPCOReader",
    # monitor
    "MonitorAxis",
    "PlotMonitor",
    "StatisticsMonitor",
    "TimingMonitor",
    "MonitorManager",
    # safe model wrapper
    "SafeModel",
    "SafeModelError",
]
