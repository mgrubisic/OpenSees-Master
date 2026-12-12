# OpenSeesPy-MP on Srce HPC Clusters (Supek & Padobran): Technical Changelog & Serial-to-Parallel Migration Guide for AI/LLM Assistants

> **Purpose of this document:** Provide a complete, self-contained technical context for AI/LLM assistants when refactoring existing **single-core `openseespy-grit 3.8.7`** models into **parallel `OpenSeesPy-MP`** analyses on the Srce HPC clusters **Supek** (HPE Cray EX2500) and **Padobran**.  
> **Repository:** `https://github.com/mgrubisic/OpenSees-Master` (branch `master`)  
> **Installed environment on both clusters:** `~/venvs/opensees-mp` (Python 3.12.2), containing the custom-compiled parallel `openseespy` (`_PARALLEL_INTERPRETERS`), the editable `opensees-stko` toolkit (`python_tools/`), **Polars 2.2.0** (Rust DataFrame engine), and the native **Rust `mpco_fast 0.1.0`** PyO3 backend (`256` Rayon threads on Supek, `target-cpu=native` on Padobran).

---

## 1. What Changed Compared to Single-Core `openseespy-grit 3.8.7`

| Capability | Previous Setup (`openseespy-grit 3.8.7`) | Current Custom HPC Setup (`OpenSees-Master`, `~/venvs/opensees-mp`) |
| :--- | :--- | :--- |
| **Execution Mode** | Serial (1 CPU core per analysis) | **Parallel SPMD (`_PARALLEL_INTERPRETERS`)** via MPI + OpenMP hybrid (single-node & multi-node on Supek) |
| **Domain Partitioning** | Not available | **METIS 5.1.0** (`idx_t=32`) via `ops.partition()` with fixed `-ufactor` support |
| **Implicit Parallel Solver** | Serial `UmfPack` / `BandGeneral` / `ProfileSPD` | **Parallel MUMPS** (`ops.system("Mumps", "-ICNTL14", 80)`) with OpenMP + ScaLAPACK / Cray LibSci |
| **Explicit Parallel Solver** | Serial diagonal / full | **`ops.system("MPIDiagonal")`** (zero factorization, pure MPI scaling up to 128–256+ cores) |
| **Explicit Bathe Integrator** | Unregistered / broken flag parsing in Python | **Registered & fixed in Python** (`ops.integrator("ExplicitBathe", ...)`, no stdout spam) |
| **HDF5 / `MPCORecorder`** | Serial `.mpco` only | **Parallel `.part-<pid>.mpco`** with opt-in **`-sync`** stage synchronization across MPI ranks |
| **MPI Shutdown (`mpi4py`)** | N/A | **Safe `MPI_Finalized` guard** in `MPI_MachineBroker` — clean exit code 0 alongside `mpi4py` |
| **Python Analysis & Post-Processing Stack** | Ad-hoc per-script loops & slow full-array `h5py` reads | **`opensees-stko 0.1.0`** + **`polars 2.2.0`** + **Rust `mpco_fast 0.1.0`** pre-installed in `~/venvs/opensees-mp` (adaptive solvers, energy balance, IDA/MSA/NLTH EDP monitor & fragility, 3-level fast `.mpco` post-processing [`mmap` / Parquet+Polars / native Rust], `SafeModel`, MPI monitor, PEP 561 stubs) |

---

## 2. Custom C++ Fixes & Enhancements Included in the HPC Build

All fixes below are compiled into `~/venvs/opensees-mp/lib/python3.12/site-packages/openseespy/opensees.so` on **both Supek and Padobran** (and submitted upstream to `OpenSees/OpenSees` as PRs `#1876`–`#1881`):

1. **Parallel Python Build Option (`OPENSEES_PYTHON_PARALLEL_INTERPRETERS`):**
   - Enables compiling the `openseespy` shared library (`opensees.so`) with `-D_PARALLEL_INTERPRETERS`, MPI, METIS, MUMPS, ScaLAPACK, and HDF5.
2. **`MPCORecorder` Opt-In `-sync` Stage Synchronization (`SRC/recorder/MPCORecorder.cpp`, PR `#1876` — merged upstream):**
   - In parallel runs (`_PARALLEL_INTERPRETERS`), `domainChange()` / element removal / staged analysis can occur on some partitions and not others, causing `MODEL_STAGE[k]` indices to desynchronize across `.part-<pid>.mpco` files.
   - Passing `"-sync"` to `ops.recorder("mpco", ...)` performs a lightweight `MPI_Allreduce` so all ranks stay synchronized on the exact same `MODEL_STAGE[k]` index. Verified with a 5-test MPI suite on both OpenMPI 4.1.1 (Padobran) and Cray MPICH 8.1.26 (Supek).
3. **`OPS_MumpsSolver` Argument Parsing Fix (`SRC/interpreter/OpenSeesCommands.cpp`, PR `#1877` — merged upstream):**
   - Fixed argument-count guard (`>= 2`) so options like `ops.system("Mumps", "-ICNTL14", 80)` work reliably in Python and sequential fallback uses the proper `MumpsSOE*` type.
4. **`OPS_partition` `-ufactor` & 32-bit METIS ABI Guard (`SRC/interpreter/OpenSeesMiscCommands.cpp`, PR `#1878`):**
   - Fixed `-ufactor` option assignment and added a compile-time `static_assert` ensuring 32-bit METIS `idx_t` alignment.
5. **`MPI_MachineBroker` `MPI_Finalized` Guard (`SRC/actor/machineBroker/MPI_MachineBroker.cpp`, PR `#1879`):**
   - Prevents double `MPI_Finalize()` crashes when Python scripts use both `openseespy.opensees` and `mpi4py`.
6. **`ExplicitBathe` Python Registration & Parsing Fix (`SRC/analysis/integrator/ExplicitBathe.cpp`, `OpenSeesCommands.cpp`, PR `#1880`):**
   - Registered `ExplicitBathe` in the Python interpreter, updated `OPS_ExplicitBathe()` to parse the numeric `compute_critical_timestep` flag via `OPS_GetIntInput()` first (rewinding on failure, matching `ZeroLength`/`BrickUP` without checking sentinel strings), and removed per-step `max acceleration` debug spam.

---

## 3. Hardware & Environment Comparison: Supek vs. Padobran

| Property | **Supek** (Preferred for Large / Multi-Node Models) | **Padobran** (Great for Single-Node / High-RAM Jobs) |
| :--- | :--- | :--- |
| **Architecture** | HPE Cray EX2500 — 2× AMD EPYC 7763 (Milan) | 2× AMD EPYC 7713 (Milan) |
| **Physical Cores / Node** | **128 physical cores** (256 logical threads, SMT=2!) | **128 physical cores** |
| **RAM / Node** | ~241 GB (`cpu`), **4 TB** (`bigmem`) | **486 GB** (`cpu`), **900+ GB** (`bigmem`) |
| **Interconnect** | **HPE Cray Slingshot 200 Gbps** (true multi-node MPI scaling) | Single-node preferred (Ethernet/slower inter-node) |
| **MPI / Compiler Stack** | `PrgEnv-gnu/8.5.0`, `gcc-native/12.2`, `cray-mpich 8.1.26`, `cray-libsci`, `cray-pals` | `utils/gcc/12`, `mpi/openmpi-x86_64` (4.1.1), `libs/openblas/0.3.21`, `libs/scalapack/2.1.0` |
| **HDF5 Module** | `cray-hdf5/1.14.3.5` | `libs/hdf5/1.14.6` |
| **Fast Scratch / I/O** | **`/lustre`** (NVMe flash over Slingshot) or local `/scratch` | **`/beegfs`** or node-local `/scratch` |
| **PBS Template in Repo** | `hpc/run_supek_mp.pbs` | `hpc/run_padobran_mp.pbs` |
| **Queues / Walltime** | `cpu` (168 h), `cpu-test` (1 h, ≤256 cores), `bigmem` (168 h) | `cpu` (168 h), `cpu_30` (720 h), `cpu_180` (4320 h), `bigmem` (168 h) |

### Recommended MPI × OpenMP Layouts

* **Implicit nonlinear analysis (`Mumps`):**
  * **Supek (1 full node, 128 cores):** `MPI_NP=32, PPN=32, OMP_NT=4` (`select=1:ncpus=128:mpiprocs=32:ompthreads=4:mem=230gb`)
  * **Supek (1 socket, 64 cores):** `MPI_NP=16, PPN=16, OMP_NT=4` or `32 × 2`
  * **Supek (2 nodes over Slingshot, 256 cores):** `MPI_NP=64, PPN=32, OMP_NT=4` with `-l place=scatter`
  * **Padobran (64 cores):** `MPI_NP=16, OMP_NT=4` or `MPI_NP=8, OMP_NT=8` (1 rank per L3 CCX)
* **Explicit dynamic analysis (`MPIDiagonal` + `ExplicitBathe` / `ExplicitDifference`):**
  * **Pure MPI (`OMP_NT=1`)**: `128 × 1` (1 Supek node), `256 × 1` (2 Supek nodes), or `64 × 1` / `128 × 1` (Padobran).
* **Parametric / IDA / MSA / NLTH suites of small-to-medium models (< ~5,000 DOFs):**
  * Do **not** split a tiny model across 64 MPI ranks (communication overhead dominates). Instead, run **many independent earthquakes concurrently** (PBS job arrays or `mpi4py` worker pool, 1–4 cores per earthquake) and aggregate EDPs with `opensees_stko.edp_observer` / `stko-edp-aggregate`.

---

## 4. Mandatory Rules When Converting a Serial OpenSeesPy Model to Parallel OpenSeesPy-MP

When refactoring any existing 1-core `openseespy-grit` script to parallel `OpenSeesPy-MP`, **apply all 8 rules below**:

### Rule 1 — Understand SPMD Execution & Guard All Side Effects
Every MPI rank executes the entire Python script from line 1.
```python
import openseespy.opensees as ops

pid = ops.getPID()
np_ = ops.getNP()

if pid == 0:
    os.makedirs(out_dir, exist_ok=True)
    print(f"Running on {np_} MPI ranks", flush=True)
ops.barrier()
```
* **Never** let all ranks simultaneously write to the same text/CSV/JSON/PNG file. Only rank 0 writes summary files, `.plt`, `.stats`, `.ebal`, `.edp`, and plots.

### Rule 2 — Build Identically, Then Call `ops.partition()` ONCE Before Analysis & Recorders
```python
# 1. Build nodes, materials, sections, elements, masses, fixities, MP constraints
#    identically on all ranks.
# 2. Partition the domain across MPI ranks (METIS):
if ops.getNP() > 1:
    ops.partition()  # or ops.partition("-ufactor", 30)
```
* Call `ops.partition()` **after** mesh/element/constraint creation and **before** defining `MPCORecorder`, `system`, `numberer`, `analysis`, and `eigen`.
* After `ops.partition()`, each rank holds only its own subset of elements and nodes (plus shared interface/boundary nodes). Always check `node_tag in set(ops.getNodeTags())` before querying `ops.nodeDisp(node_tag, ...)` directly, or use the MPI-safe helpers in `opensees_stko` (`MonitorManager`, `EdpObserver`, `EnergyBalanceTracker`).

### Rule 3 — Switch Linear Solver (`ops.system`)
* **Implicit static or transient:** Replace `UmfPack` / `BandGeneral` / `ProfileSPD` / `FullGeneral` with:
  ```python
  ops.system("Mumps", "-ICNTL14", 80)  # increase ICNTL14 to 120-200 if MUMPS reports -8/-9 workspace error
  ```
* **Explicit transient:** Use:
  ```python
  ops.system("MPIDiagonal")
  ```

### Rule 4 — Switch Numberer (`ops.numberer`)
* Replace `ops.numberer("RCM")` / `"Plain"` with:
  ```python
  ops.numberer("ParallelRCM")  # or "ParallelPlain"
  ```

### Rule 5 — Choose the Right Parallel Integrator
* **Static displacement control (pushover / cyclic):**
  * Replace `DisplacementControl` with **`ParallelDisplacementControl`** when `ops.getNP() > 1` (or use `opensees_stko.AdaptiveDisplacementControl`, which switches automatically!).
  * **Do NOT use `DistributedDisplacementControl`** — that integrator is for `_PARALLEL_PROCESSING`, not `_PARALLEL_INTERPRETERS`.
* **Static load control:** `ops.integrator("LoadControl", dlam)` works unchanged.
* **Implicit transient:** `Newmark`, `HHT`, `TRBDF2` work unchanged.
* **Explicit transient:** `ExplicitBathe`, `ExplicitDifference`, `CentralDifference` work directly with `MPIDiagonal`.

### Rule 6 — Constraints & Eigenvalue Pitfall (Especially with Chained `equalDOF`/`rigidLink`)
* If the model has **no chained MP constraints**, `ops.constraints("Transformation")` works cleanly in both serial and parallel.
* If the model has **chained MP constraints** (`A -> B -> C`, e.g., `rigidDiaphragm` + `equalDOF`/`rigidLink`), **`Transformation` silently drops nodal mass** whenever a secondary node tag is smaller than its intermediate primary node tag (see `OpenSees/OpenSees#1443`). Fix either by:
  1. Rewiring MP constraints into a **star topology** (all secondary nodes pointing to one root primary node), OR
  2. Using **`ops.constraints("Auto", "-autoPenalty", 6.0)`** (SPs via Transformation, MPs via auto-scaled Penalty) with two strict rules:
     * Call `ops.constraints("Auto", ...)` **BEFORE** `ops.eigen(...)` (after `ops.wipeAnalysis()`).
     * **NEVER** call `ops.eigen("-fullGenLapack", ...)` with `Auto` or `Penalty` (produces spurious $\lambda \approx 1.0$, $T \approx 6.2832\text{ s}$ modes). Always use default `ops.eigen(num_modes)` (`-genBandArpack`).

### Rule 7 — Parallel Recorders, `MPCORecorder -sync`, and Boundary-Node Reduction
* **Unique per-rank filenames:** Never point two MPI ranks to the same `.mpco` or `.out` file.
* **Use `-sync` on `MPCORecorder`** for parallel runs (especially multi-stage / gravity + seismic / element removal):
  ```python
  from opensees_stko import MPCORecorderConfig, add_mpco_recorder
  rec_tag, mpco_path = add_mpco_recorder(
      ops,
      MPCORecorderConfig(
          filepath="/lustre/home/<user>/runs/model.mpco",  # ASCII-only path!
          nodal_results=("displacement", "acceleration", "reactionForce"),
          element_results=("localForce", "section.force"),
          dt=0.02,
          sync=True,  # auto-adds .part-<pid>.mpco and -sync when np > 1
      ),
  )
  ```
* **Boundary-node aggregation rule** (for any node shared across multiple MPI partitions):
  * **Kinematics** (`nodeDisp`, `nodeVel`, `nodeAccel`, pressure): **AVERAGE** across owning partitions.
  * **Forces / Reactions** (`nodeReaction`, `rayleighForce`, `unbalancedForce`): **SUM** across owning partitions.
  * (`MPCOReader`, `MonitorManager`, `EdpObserver`, and `EnergyBalanceTracker` in `opensees_stko` enforce this rule automatically.)

### Rule 8 — Cluster-Specific PBS Traps (Do NOT Break These)
* **Supek (Cray PALS `venv` symlink bug):** Cray PALS `mpiexec` calls `realpath()` on `~/venvs/opensees-mp/bin/python`, dereferencing it to `/apps/utils/python/3.12.2/bin/python3` so Python stops seeing `pyvenv.cfg`. **Always export `PYTHONPATH` to the venv's `site-packages`** (already implemented in `hpc/run_supek_mp.pbs`).
* **Supek (SMT=2 binding):** Always specify `:mpiprocs=<PPN>:ompthreads=<OMP_NT>` in `#PBS -l select=...` and launch with `mpiexec -n ${MPI_NP} --ppn ${PPN} --depth ${OMP_NT} --cpu-bind depth`. Without `:mpiprocs=`, PALS collapses ranks onto 1 core!
* **Padobran (`set +u` around Lmod):** Wrap `source /etc/profile` and `module load` in `set +u ... set -u` (`utils/gcc/12`, `mpi/openmpi-x86_64`, `libs/openblas/0.3.21`, `libs/scalapack/2.1.0`, `libs/hdf5/1.14.6`, `utils/python/3.12.2`).
* **Headless plotting & threading:** Always export `MPLBACKEND=Agg`, `OMP_PROC_BIND=close`, `OMP_PLACES=cores`, `PYTHONUNBUFFERED=1`.
* **I/O location:** Write `.mpco` / `.ebal` / `.plt` outputs to `/lustre` (Supek) or `/beegfs` / `/scratch` (Padobran), never large HDF5 outputs to `/home`.

---

## 5. Pre-Installed Pure-Python Toolkit (`opensees_stko`) Available on Both Clusters

The package `opensees-stko 0.1.0` (`python_tools/opensees_stko/`) is already installed in editable mode inside `~/venvs/opensees-mp` on both Supek and Padobran. Prefer using it over writing ad-hoc loops:

| Module / Class | What It Does (Serial & MPI-Safe) |
| :--- | :--- |
| `AdaptiveTransient`, `AdaptiveDisplacementControl`, `AdaptiveLoadControl`, `AdaptiveConfig`, `default_algorithm_fallbacks()` | STKO-style adaptive time/displacement/load stepping with multi-algorithm fallback chain (`ModifiedNewton → NewtonLineSearch → KrylovNewton → BFGS → ModifiedNewton(-initial)`), automatic `ParallelDisplacementControl` in MPI, rank-0 logging, and `on_before_step` / `on_after_step` hooks. |
| `EnergyBalanceTracker`, `EnergyBalanceData` | Incremental OpenSeesPy energy-balance evaluator (`Input`, `Kinetic`, `Strain`, `RayleighAlphaM`, `Error`, MPI-safe without boundary double-counting); writes STKO `.ebal` CSV and optionally signals the adaptive solver to cut `dt` if `max_error_percent` is exceeded. |
| `EdpObserver`, `StoryDriftDef`, `SuiteManifest`, `aggregate_suite`, `format_suite_summary`, `plot_suite_summary`, CLI `stko-edp-aggregate` | Automated **Code / IDA / MSA** NLTH suite observer & aggregator (100% compatible with integrated ASDEA `STKOEdpMonitor` + Baker 2015 binomial MLE lognormal collapse fragility). Headless on HPC; live desktop GUI via `python -m opensees_stko.edp_monitor <suite_dir>`. |
| `MPCORecorderConfig`, `add_mpco_recorder`, `MPCOReader`, `compute_interstory_drift`, `compute_hysteretic_energy`, `compute_envelopes`, `compute_base_shear` | Validated `MPCORecorder` registration (ASCII check, `-N`/`-E`/`-T`/`-R`/`-sync`, `.part-<pid>.mpco`) + **Level-1/Level-3 high-speed `MPCOReader`** (`use_mmap=True`, `backend="auto"` automatically engages native Rust `mpco_fast` for zero-copy parallel multi-partition reads, nodal + element results, automatic `AVG`/`SUM` boundary reduction, and **low-RAM streaming all-node envelopes** via `reader.get_nodal_envelopes()`). |
| `MPCOExportSpec`, `export_mpco_to_parquet`, `export_suite_to_parquet`, `MPCOParquetAnalytics`, CLI `stko-mpco-export` (`opensees_stko.mpco_polars`) | **Level-2 HPC ETL & Polars (Rust) lazy/streaming analytics**: lock-free parallel `MPCO -> ZSTD Parquet` export across 10–500+ earthquake records (`runs.json` or explicit list, `skip_existing=True`, optional `float32`) + pure-Polars drifts, hysteretic energies, envelopes, and per-IM IDA/MSA fragility summaries (`compute_ida_summary_polars`). |
| `MonitorManager`, `MonitorAxis`, `PlotMonitor`, `StatisticsMonitor`, `TimingMonitor` | Writes STKO-compatible `.plt`, `.stats`, `.tim` files on rank 0 with MPI `SUM`/`AVG` boundary aggregation. |
| `SafeModel`, `SafeModelError` | Drop-in safety wrapper over `ops` (inspired by Xara): validates explicit `pattern=` on loads, detects Issue #1443 chained MP constraints, blocks `Auto`/`Penalty` + `-fullGenLapack` eigen bugs, and guards parallel MPI commands (`ParallelRCM`, `Mumps`/`MPIDiagonal`, `ParallelDisplacementControl`). |
| `openseespy-stubs` (PEP 561 `.pyi`) | Automatically installed via `pip install -e python_tools`; provides full IDE autocomplete & type checking for `import openseespy.opensees as ops` including parallel MP commands. |

### High-Speed 3-Level `.mpco` Post-Processing (Pre-Installed on Both Clusters)

Standard OpenSees `MPCORecorder` writes every `STEP_i` as contiguous, uncompressed `H5T_IEEE_F64LE` bytes. Both `~/venvs/opensees-mp` environments on Supek and Padobran have all 3 acceleration levels pre-installed (`hpc/build_mpco_fast.sh`; full guide & benchmarks in `hpc/MPCO_FAST_POSTPROCESSING.md`):

* **Direct single/multi-part `.mpco` analysis (Level 3 Rust `mpco_fast` automatic, Level 1 Python `mmap` fallback):**
  * `with MPCOReader("results/model.mpco") as reader:` automatically activates `mpco_fast` (`backend="auto"`): GIL-free Rayon multi-partition reads (`~148×` faster than full-array `h5py`), low-RAM streaming global envelopes over all 50k–500k nodes (`reader.get_nodal_envelopes("displacement")`, ~3 MB RAM instead of 386+ MB), and parallel 3D hysteretic energy (`compute_hysteretic_energy`).
  * Control Rust thread count on HPC nodes with `export RAYON_NUM_THREADS=32` (and `export POLARS_MAX_THREADS=32`).
* **Multi-record IDA/MSA suites of 10–500+ earthquakes (Level 3 + Level 2 Parquet/Polars):**
  * Run `stko-mpco-export --suite-dir <dir> --out <parquet_dir> --nodes ... --stories-json ... --workers 32 --skip-existing` once on the cluster (uses `spawn` multiprocessing to avoid Linux `fork()` deadlocks with Rayon/MPI), shrinking multi-GB `.mpco` archives by `50×–5,000×` into compact ZSTD Parquet tables.
  * Analyze all records interactively with `MPCOParquetAnalytics(parquet_dir)` using Polars `engine="streaming"`.

### Build-Time Performance & MKL Options (`hpc/build_supek_mp.sh`, `hpc/build_padobran_mp.sh`)

* **Zen 3 / Milan Compiler Flags (default):** Both cluster build scripts compile with `ARCH_FLAGS="-O3 -march=znver3 -fno-math-errno -fno-stack-protector -fPIC"` (IEEE-754 safe — no `-ffast-math` — inspired by Xara's CMake optimization profile). Override via `ARCH_FLAGS="..."` if needed.
* **Optional Intel oneAPI MKL Backend (`USE_MKL=1`):** Both clusters provide Intel oneAPI MKL (`utils/intel-oneapi-mkl/2023.1.0` on Supek, `2023.2.0` on Padobran). Default builds use Cray LibSci (Supek) and OpenBLAS + ScaLAPACK (Padobran); pass `USE_MKL=1 REBUILD_DEPS=1 CLEAN_OPENSEES=1` to link `Mumps` / `UmfPack` against MKL LP64 GNU-threaded BLAS/LAPACK/ScaLAPACK. *(Note: `OpenSees` does not yet expose `PARDISOGenLinSOE` to the Python interpreter; for native PARDISO, stateless `Model()`, or 3D geometrically-exact `ExactFrame3d` beams, use `peer-open-source/xara` in a separate venv.)*

---

## 6. Minimal Before → After Migration Example

### Before (Serial `openseespy-grit 3.8.7`, 1 core)
```python
import openseespy.opensees as ops

# build model...
ops.recorder("mpco", "results/model.mpco", "-N", "displacement", "reactionForce", "-T", "dt", 0.02)
ops.constraints("Transformation")
ops.numberer("RCM")
ops.system("UmfPack")
ops.test("NormDispIncr", 1e-8, 25)
ops.algorithm("Newton")
ops.integrator("Newmark", 0.5, 0.25)
ops.analysis("Transient")
for _ in range(1500):
    ops.analyze(1, 0.02)
```

### After (Parallel `OpenSeesPy-MP` + `opensees_stko` on Supek or Padobran)
```python
import os
import openseespy.opensees as ops
from opensees_stko import (
    AdaptiveConfig, AlgorithmSpec, AdaptiveTransient, default_algorithm_fallbacks,
    EnergyBalanceTracker, EdpObserver, StoryDriftDef,
    MPCORecorderConfig, add_mpco_recorder, MonitorManager, MonitorAxis,
)

pid, np_ = ops.getPID(), ops.getNP()
out_dir = os.environ.get("RUN_OUT_DIR", "./results")
if pid == 0:
    os.makedirs(out_dir, exist_ok=True)
ops.barrier()

# 1. Build full model identically on all ranks...

# 2. Partition domain across MPI ranks BEFORE recorders & analysis:
if np_ > 1:
    ops.partition()

# 3. Parallel MPCO recorder (auto .part-<pid>.mpco + -sync + ASCII check):
add_mpco_recorder(
    ops,
    MPCORecorderConfig(
        filepath=os.path.join(out_dir, "model.mpco"),
        nodal_results=("displacement", "acceleration", "reactionForce"),
        element_results=("localForce",),
        dt=0.02,
        sync=True,
    ),
)

# 4. Parallel analysis setup:
ops.constraints("Transformation")            # or ops.constraints("Auto", "-autoPenalty", 6.0) if chained MPs
ops.numberer("ParallelRCM")
ops.system("Mumps", "-ICNTL14", 80)          # or ops.system("MPIDiagonal") for ExplicitBathe
ops.test("NormDispIncr", 1e-8, 25)
ops.algorithm("Newton")
ops.integrator("Newmark", 0.5, 0.25)
ops.analysis("Transient")

# 5. Adaptive transient run + Energy Balance + MPI Monitor + EDP Observer:
cfg = AdaptiveConfig(
    desired_iter=6, max_iter=25, min_factor=1e-4,
    primary_algorithm=AlgorithmSpec("Newton"),
    fallback_algorithms=default_algorithm_fallbacks(),
    primary_test=("NormDispIncr", 1e-8, 25),
)
ebal = EnergyBalanceTracker(
    ops, filepath=os.path.join(out_dir, "model.ebal"),
    ground_accel_fn=lambda t: ops.getLoadFactor(1), ground_accel_dof=1,
)
obs = EdpObserver(
    ops, run_dir=out_dir, t_end=30.0,
    stories=[StoryDriftDef("S1", bot_node=1, top_node=2, height=3.5, dof=1)],
    base_nodes=[1], base_dof=1,
)
monitors = MonitorManager(ops, out_dir=out_dir)
monitors.add_plot(
    "RoofDisp",
    x_axis=MonitorAxis("Pseudo Time"),
    y_axis=MonitorAxis("Displacement", nodes=[2], component="X"),
)

solver = AdaptiveTransient(
    ops, total_duration=30.0, initial_dt=0.02,
    integrator_spec=("Newmark", 0.5, 0.25), config=cfg,
)
solver.add_hook(on_after=ebal)
solver.add_hook(on_after=obs)
solver.add_hook(on_after=monitors)
res = solver.run()

obs.flush(force=True)
ebal.close()
monitors.close()
ops.wipe()
```

### Submitting the Parallel Script

* **On Supek (128 cores = 32 MPI × 4 OpenMP, implicit MUMPS):**
  ```bash
  qsub -l select=1:ncpus=128:mpiprocs=32:ompthreads=4:mem=230gb \
       -v SCRIPT=my_parallel_model.py,MPI_NP=32,PPN=32,OMP_NT=4 \
       hpc/run_supek_mp.pbs
  ```
* **On Supek (2 nodes = 256 cores, explicit `MPIDiagonal` + `ExplicitBathe`):**
  ```bash
  qsub -l select=2:ncpus=128:mpiprocs=128:ompthreads=1:mem=230gb -l place=scatter \
       -v SCRIPT=my_explicit_model.py,MPI_NP=256,PPN=128,OMP_NT=1 \
       hpc/run_supek_mp.pbs
  ```
* **On Padobran (64 cores = 16 MPI × 4 OpenMP, implicit MUMPS):**
  ```bash
  qsub -v SCRIPT=my_parallel_model.py,MPI_NP=16,OMP_NT=4 \
       hpc/run_padobran_mp.pbs
  ```
