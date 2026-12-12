# ASDEA STKO Tools & Workflows for OpenSeesPy (Local & HPC)

This document catalogs the OpenSeesPy-applicable components from ASDEA's two public STKO repositories:

* [external_solvers_STKO](https://github.com/mgrubisic/external_solvers_STKO) (fork of `ASDEAsoft/external_solvers_STKO`)
* [STKOPlugIns](https://github.com/mgrubisic/STKOPlugIns) (fork of `ASDEAsoft/STKOPlugIns`)

and documents their pure-Python, `PyMpc`-free integration in [`python_tools/opensees_stko`](../python_tools/opensees_stko/) for both local workstations and HPC clusters (Srce **Supek** and **Padobran**).

---

## 1. Systematic Inventory of STKO Repositories for OpenSeesPy

| Component | Source Repo | Depends on `PyMpc`? | Applicability to OpenSeesPy | Status in `python_tools/opensees_stko` |
| :--- | :--- | :---: | :--- | :--- |
| **`STKOEdpMonitor/`** (`nlth_edp_aggregate.py`, `edp_realtime.py`, Qt viewer) | `external_solvers_STKO` | **No** | Directly usable for Code-based NLTH, IDA (spaghetti + fractiles + Baker 2015 binomial MLE fragility), MSA (stripes + fragility), and live `LIVE` / `DONE_OK` / `DONE_COLLAPSE` tracking | **Integrated** in `opensees_stko.edp_monitor` + pure-Python `edp_observer.py` & headless CLI |
| **`STKOMonitor/`** (`energy_balance_data.py`, `.plt`/`.stats`/`.tim` live viewer) | `external_solvers_STKO` | **No** | Directly usable standalone Qt app + zero-dependency `.ebal` CSV reader | **Integrated** (`energy_balance.py` reader + OpenSeesPy `EnergyBalanceTracker` writer) |
| **Adaptive analysis templates** (`template_trans_rev.tcl`, `template_dc_rev.tcl`, `template_lc_rev.tcl`) | `external_solvers_STKO` | **No** (Tcl) | Proven step-size adaptation by iteration count (`desired_iter`, `max_iter`, `min_factor`, `max_factor`) + MPI `ParallelDisplacementControl` | **Translated & enhanced** in `adaptive.py` (with algorithm fallback chain & custom error hooks) |
| **`MPCORecorder.py`** | `external_solvers_STKO` | Yes (GUI wrapper) | Authoritative catalog of `-N` / `-E` / `-T` / `-R` options, ASCII path guard, and `.part-<pid>.mpco` naming | **Translated & expanded** in `mpco.py` (validated builder with `-sync` + pure `h5py` `MPCOReader`) |
| **`monitor.py`** | `external_solvers_STKO` | Yes (GUI wrapper) | Real-time `.plt`/`.stats`/`.tim` output and MPI boundary aggregation (`SUM` for reactions, `AVG` for disp/vel/acc) | **Translated** in `monitor.py` (`MonitorManager`, `PlotMonitor`, `StatisticsMonitor`, `TimingMonitor`) |
| **`nodeOnAllPartitions.py`** | `external_solvers_STKO` | Yes (GUI wrapper) | HPC pattern: ensure control/monitored nodes exist on all partitions where needed | Reference pattern for OpenSeesPy-MP |
| **`ASDEmbeddedNodeElementUtils.py`** + PDF manuals | `external_solvers_STKO` | **No** (`numpy`) | Isoparametric/tetrahedral weights for embedded nodes/rebar + technical PDFs (`ASDEmbeddedNodeElement.pdf`, `ASDAbsorbingBoundaryElement.pdf`) | Reference / direct `numpy` reuse |
| **Material testers** (`physical_properties/utils/tester/template_*.tcl`, `StrainHistory.py`) | `external_solvers_STKO` | Partial | Cyclic 1D/2D/3D and drained geotechnical material verification protocols | Reference |
| **`TCLImporter/tclimport/parser.py`** | `STKOPlugIns` | **No** | Pure-Python OpenSees `.tcl` parser (`parser.py`, `tclobjects.py`, `mathutils.py`) | Reference / reusable for `.tcl` → OpenSeesPy conversion |
| **`ETABSImporter/` & `MidasGenImporter/`** | `STKOPlugIns` | Partial (`parser.py` imports `PyMpc`; utility modules are pure) | Reusable engineering helpers (`units_utils.py`, `section_utils.py`, `localaxes_utils.py`, `area_load_utils.py`, `beam_load_utils.py`) for future commercial-to-OpenSeesPy converters | Reference |
| **`NLTH/` (`mpco_evaluator.py`)**, **`SectionCutIntegrator*.py`**, **`ForceToTractionTest.py`** | `STKOPlugIns` | **Yes** (`MpcOdb`) | Require STKO C++ post-processor; useful as mathematical reference for custom `h5py` post-processing over `.mpco` files | Reference (see `MPCOReader` in `mpco.py`) |

---

## 2. Installation (Local Workstation & HPC Clusters)

Install in editable mode into your local Python environment or HPC `venv` (`~/venvs/opensees-mp` on Supek / Padobran):

```bash
pip install -e python_tools
# Optional extras:
pip install -e "python_tools[hdf5,plot]"     # adds h5py, numpy, matplotlib
pip install -e "python_tools[all]"           # adds mpi4py as well
```

Or without installing, simply add `python_tools` to `PYTHONPATH`:

```bash
export PYTHONPATH="$HOME/OpenSees-Master/python_tools:$PYTHONPATH"
```

---

## 3. Module 1 — Adaptive Solver & Energy Balance (`adaptive.py`, `energy_balance.py`)

### 3.1 Adaptive Transient, Cyclic DisplacementControl, and LoadControl

Direct Python translations of STKO's `template_trans_rev.tcl`, `template_dc_rev.tcl`, and `template_lc_rev.tcl`, extended with:

* **Multi-algorithm fallback chain** (`default_algorithm_fallbacks()`): tries `ModifiedNewton` → `NewtonLineSearch(0.8)` → `KrylovNewton` → `BFGS` → `ModifiedNewton(-initial)` before reducing `dt`/`dU`, then restores `primary_algorithm`.
* **Optional temporary test tolerance relaxation** (`relaxed_tol_factor`).
* **Automatic MPI support**: selects `ParallelDisplacementControl` when `ops.getNP() > 1`, logs only on rank 0.
* **Custom error-control hooks**: any `on_after_step(state)` callback returning a non-zero integer triggers STKO-style step reduction (e.g. if `EnergyBalanceTracker` exceeds `max_error_percent`).

```python
import openseespy.opensees as ops
from opensees_stko import (
    AdaptiveConfig,
    AlgorithmSpec,
    AdaptiveTransient,
    AdaptiveDisplacementControl,
    AdaptiveLoadControl,
    EnergyBalanceTracker,
    default_algorithm_fallbacks,
)

cfg = AdaptiveConfig(
    adaptive=True,
    desired_iter=5,
    max_iter=25,
    min_factor=1e-4,
    max_factor=1.0,
    max_factor_increment=1.5,
    primary_algorithm=AlgorithmSpec("Newton"),
    fallback_algorithms=default_algorithm_fallbacks(),
    primary_test=("NormDispIncr", 1.0e-8, 25),
)

ebal = EnergyBalanceTracker(
    ops,
    filepath="results/run01.ebal",
    ground_accel_fn=lambda t: ops.getLoadFactor(1),
    ground_accel_dof=1,
    rayleigh_alpha_m=alpha_m,
    max_error_percent=5.0,  # optional: reduce dt if energy error > 5%
)

solver = AdaptiveTransient(
    ops,
    total_duration=30.0,
    initial_dt=0.01,
    integrator_spec=("Newmark", 0.5, 0.25),
    config=cfg,
)
solver.add_hook(on_after=ebal)
res = solver.run()
ebal.close()
```

### 3.2 Reading `.ebal` Files (Compatible with Both OpenSeesPy & ASDEA STKO)

```python
from opensees_stko import EnergyBalanceData

data = EnergyBalanceData("results/run01.ebal")
data.load()
print(data.summary())  # Time, Input, Kinetic, Strain, RayleighAlphaM, Error, max_abs_error_percent
```

---

## 4. Module 2 — Automated IDA / MSA / NLTH Suites (`edp_observer.py`, `edp_monitor/`)

### 4.1 Writing `runs.json` + Per-Run `.edp` Records (HPC Job Arrays)

```python
from opensees_stko import SuiteManifest, EdpObserver, StoryDriftDef

# 1. Create suite manifest once before launching array jobs:
manifest = SuiteManifest("ida_suite", method="ida")
for rid, name in enumerate(record_names):
    for li, im in enumerate([0.2, 0.4, 0.6, 0.8, 1.0]):
        manifest.add_run(f"r{rid:02d}_L{li:02d}", im=im, record_id=rid, level_index=li, set_name=name)
manifest.save()

# 2. Inside each OpenSeesPy / OpenSeesPy-MP run, attach EdpObserver:
obs = EdpObserver(
    ops,
    run_dir=f"ida_suite/r{rid:02d}_L{li:02d}",
    t_end=total_duration,
    stories=[
        StoryDriftDef("S1", bot_node=1, top_node=2, height=3.5, dof=1),
        StoryDriftDef("S2", bot_node=2, top_node=3, height=3.2, dof=1),
    ],
    pfa_nodes=[2, 3],
    pfa_dof=1,
    ground_accel_fn=lambda t: ops.getLoadFactor(1),
    base_nodes=[1],
    base_dof=1,
    flush_every=10,
)
solver.add_hook(on_after=obs)
solver.run()
obs.flush(force=True)
```

### 4.2 Aggregating & Viewing Results (Headless on HPC or Live Desktop GUI)

* **Headless on Supek / Padobran (zero Qt needed):**
  ```bash
  stko-edp-aggregate ida_suite --edp IDR --collapse-drift 0.10 --json-out summary.json --plot ida_fragility.png
  ```
  Or in Python:
  ```python
  from opensees_stko import aggregate_suite, format_suite_summary, plot_suite_summary

  res = aggregate_suite("ida_suite", edp="IDR", collapse_drift=0.10)
  print(format_suite_summary(res))
  plot_suite_summary(res, "ida_fragility.png")
  ```
* **Live Desktop GUI (ASDEA `STKOEdpMonitor`):**
  ```bash
  python -m opensees_stko.edp_monitor ida_suite
  # or: stko-edp-monitor
  ```

---

## 5. Module 3 — `MPCORecorder` Builder/Reader & MPI Monitor (`mpco.py`, `monitor.py`)

### 5.1 Validated `MPCORecorder` Setup & Pure-Python HDF5 Extraction

```python
from opensees_stko import MPCORecorderConfig, add_mpco_recorder, MPCOReader

# Automatically validates ASCII path, result keywords, uses .part-<pid>.mpco and -sync in MPI:
rec_tag, resolved_path = add_mpco_recorder(
    ops,
    MPCORecorderConfig(
        filepath="results/building.mpco",
        nodal_results=("displacement", "acceleration", "reactionForce"),
        element_results=("localForce", "section.force"),
        dt=0.02,
        sync=True,   # passes -sync when ops.getNP() > 1 (OpenSees-Master PR #1876)
    ),
)

# Later (even on HPC without STKO/PyMpc), read single or multi-part .part-*.mpco:
with MPCOReader("results/building.mpco", use_mmap=True) as reader:
    print("Stages:", reader.stages())
    t, u_roof = reader.get_nodal_history("displacement", node_tags=[10], component=0, workers="auto")
    t, vb = reader.get_nodal_history("reactionForce", node_tags=[1, 2], component=0, workers="auto")
    # Boundary nodes across partitions are automatically averaged for disp and summed for reactions!
```

### 5.2 High-Speed Post-Processing (Level 1 `mmap` · Level 2 Parquet/Polars · Level 3 Rust `mpco_fast`)

* **Level 1 (`opensees_stko.mpco`)**: zero-copy `mmap` row-selective reads via `H5Dget_offset`, multi-process partition reading (`workers="auto"`), element result extraction (`get_element_history`), and vectorized `compute_interstory_drift`, `compute_hysteretic_energy`, `compute_envelopes`, and `compute_base_shear`.
* **Level 2 (`opensees_stko.mpco_polars`, CLI `stko-mpco-export`)**: parallel `MPCO -> ZSTD Parquet` ETL across single runs or multi-record IDA/MSA suites (`export_mpco_to_parquet`, `export_suite_to_parquet`) + lazy/streaming **Polars (Rust)** queries (`MPCOParquetAnalytics`, `compute_drifts_polars`, `compute_hysteretic_energy_polars`, `compute_envelopes_polars`, `compute_ida_summary_polars`).
* **Level 3 (`python_tools/mpco_fast/`, Rust + `PyO3` + `memmap2` + `rayon`)**: optional native Rust extension automatically used by `MPCOReader(..., backend="auto")` (`pip install --no-deps --no-build-isolation python_tools/mpco_fast` or `bash hpc/build_mpco_fast.sh`) for GIL-free parallel multi-partition reads, low-RAM streaming all-node envelopes (`get_nodal_envelopes`), and parallel 3D hysteretic energy & drift kernels.

Install with `pip install -e "python_tools[fast]"` and see [`hpc/MPCO_FAST_POSTPROCESSING.md`](MPCO_FAST_POSTPROCESSING.md) for complete examples, PBS/SLURM scripts, and measured benchmarks.

### 5.3 Real-Time STKO-Compatible Monitor with MPI Partition Aggregation

```python
from opensees_stko import MonitorManager, MonitorAxis

monitors = MonitorManager(ops, out_dir="results/run01")
monitors.add_plot(
    "Pushover_Curve",
    x_axis=MonitorAxis("Displacement", nodes=[10], component="X"),
    y_axis=MonitorAxis("Reaction Force", nodes=[1, 2], component="X", operation="Sum", scale=-1.0),
)
solver.add_hook(on_after=monitors)
# Writes Pushover_Curve.plt, STKO_monitor_statistics.stats, and STKO_time_monitor.tim
# (rank 0 only; MPI boundary nodes use SUM for reactions and AVG for kinematics).
```
