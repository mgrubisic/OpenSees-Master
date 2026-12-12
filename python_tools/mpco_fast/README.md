# `mpco-fast` — Level-3 Rust (`PyO3` + `memmap2` + `rayon`) Backend for OpenSees `.mpco`

Optional native Rust accelerator automatically detected and used by `opensees_stko.mpco.MPCOReader` (Level 3).

## What It Accelerates

Standard OpenSees `MPCORecorder` writes every `STEP_i` dataset as contiguous, uncompressed `H5T_IEEE_F64LE` bytes. Once `MPCOReader` resolves dataset byte offsets via `H5Dget_offset`, `mpco_fast`:

1. Maps all single or multi-partition `.part-*.mpco` files read-only via `memmap2`.
2. Releases the Python GIL and reads **only requested node/element rows** in parallel across all CPU cores via `rayon` (zero `libhdf5` lock contention, zero `ProcessPoolExecutor` spawn cost, zero pickle copies).
3. Performs MPI boundary-node reduction (`avg` for kinematics, `sum` for reactions/forces) directly in Rust.
4. Supports **low-RAM streaming envelopes** (`envelopes_mmap_multipart`) across all 100,000+ nodes of multi-GB `.mpco` files without allocating the full `(n_steps, n_nodes, n_comp)` array in memory.
5. Provides `rayon`-parallelized `hysteretic_energy_f64` and `interstory_drifts_f64` kernels.

## Build & Install

Requires Rust (`rustc`/`cargo`) and `maturin`:

```bash
pip install maturin
pip install --no-build-isolation python_tools/mpco_fast
# or in-place editable release build:
cd python_tools/mpco_fast && maturin develop --release
```

On HPC clusters (Supek / Padobran), use `bash hpc/build_mpco_fast.sh`.
