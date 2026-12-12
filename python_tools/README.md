# `opensees-stko` — Pure-Python STKO Workflows for OpenSeesPy (Local & HPC)

Pure-Python toolkit integrating proven ASDEA STKO workflows directly into **OpenSeesPy** and **OpenSeesPy-MP** (no `PyMpc` required):

* `opensees_stko.adaptive` — Adaptive Transient, Cyclic DisplacementControl, and LoadControl solvers with algorithm fallback chain and custom error-control hooks.
* `opensees_stko.energy_balance` — Pure-Python incremental energy balance tracker (writes STKO `.ebal` CSV) + STKO `EnergyBalanceData` reader.
* `opensees_stko.edp_observer` & `opensees_stko.edp_monitor` — Runtime EDP observer (`IDR`, `RDR`, `PFA`, `PFV`, `BaseShear`, custom), `runs.json` manifest builder, full ASDEA `STKOEdpMonitor` aggregator (`code` / `ida` / `msa` + Baker 2015 MLE collapse fragility), realtime classifier (`LIVE` / `DONE_OK` / `DONE_COLLAPSE`), headless CLI (`stko-edp-aggregate`), and standalone desktop GUI.
* `opensees_stko.mpco` — Validated `MPCORecorder` builder (ASCII check, `-N`/`-E`/`-T`/`-R`/`-sync`, MPI `.part-<pid>.mpco` naming) + **Level-1 high-performance `MPCOReader`** (zero-copy `mmap` + `H5Dget_offset` row-selective reads, multi-process partition parallelism, nodal & element results, vectorized inter-story drifts, hysteretic energies, envelopes, and base shear).
* `opensees_stko.mpco_polars` — **Level-2 HPC Parquet ETL & Polars (Rust) lazy analytics** (`export_mpco_to_parquet`, parallel multi-record `export_suite_to_parquet`, CLI `stko-mpco-export`, and `MPCOParquetAnalytics` for streaming multi-GB IDA/MSA drifts, hysteretic energies, envelopes, and fragility statistics).
* `mpco_fast` (`python_tools/mpco_fast/`) — Optional **Level-3 native Rust (`PyO3` + `memmap2` + `rayon`, `abi3-py39`) backend** automatically used by `MPCOReader` when installed (`pip install --no-deps --no-build-isolation python_tools/mpco_fast` or `bash hpc/build_mpco_fast.sh` on Supek/Padobran): GIL-free parallel multi-partition reads, low-RAM streaming global envelopes (`get_nodal_envelopes`), and parallel 3D hysteretic energy & drift kernels.
* `opensees_stko.monitor` — STKO-compatible `.plt` / `.stats` / `.tim` real-time monitor with MPI partition-boundary aggregation (`SUM` for reactions, `AVG` for kinematics).
* `opensees_stko.safe_ops` (`SafeModel`) — Lightweight drop-in safety wrapper inspired by Xara: explicit `pattern=` validation on loads, automatic Issue #1443 chained MP-constraint detection, `Auto` + `-fullGenLapack` eigen guard, and parallel OpenSeesPy-MP guards.
* `openseespy-stubs/` — PEP 561 `.pyi` type stubs automatically installed alongside `opensees-stko` for IDE autocomplete (VS Code Pylance / PyCharm / mypy).

## Quick Install

```bash
pip install -e python_tools
pip install -e "python_tools[fast,plot]"   # includes h5py, numpy, polars (Rust), matplotlib
```

## Run Tests

```bash
python python_tools/tests/test_opensees_stko.py
```

## Adaptive Solver Flowcharts (TikZ / PDF / PNG)

Visual flowcharts for every adaptive analysis class in `opensees_stko/adaptive.py` are provided in `python_tools/docs/flowcharts/` (`.tex`, `.pdf`, and 300 DPI `.png`):

* `adaptive_transient_flowchart` — `AdaptiveTransient` (transient dynamic analysis)
* `adaptive_displacement_control_flowchart` — `AdaptiveDisplacementControl` (monotonic/cyclic pushover + auto MPI `ParallelDisplacementControl`)
* `adaptive_load_control_flowchart` — `AdaptiveLoadControl` (gravity staging / force-controlled static analysis)
* `adaptive_attempt_step_and_factor_flowchart` — Shared `_attempt_step()` multi-algorithm fallback chain & STKO adaptive factor equations

See [`hpc/STKO_OPENSEESPY_TOOLS.md`](../hpc/STKO_OPENSEESPY_TOOLS.md) and [`hpc/MPCO_FAST_POSTPROCESSING.md`](../hpc/MPCO_FAST_POSTPROCESSING.md) for complete documentation, Polars/Parquet recipes, and HPC examples.
