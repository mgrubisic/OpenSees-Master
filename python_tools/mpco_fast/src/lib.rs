//! mpco_fast — Level-3 Rust (PyO3 + memmap2 + rayon) backend for OpenSees MPCORecorder.
//!
//! Standard OpenSees `MPCORecorder` writes every `STEP_i` dataset as contiguous,
//! uncompressed IEEE-754 little-endian `f64` (`H5T_IEEE_F64LE`) at a fixed byte
//! offset retrievable via `H5Dget_offset`.
//!
//! Once Python inspects those offsets once via `h5py.h5d`, this crate:
//! - memory-maps single or multi-partition `.part-*.mpco` files read-only (`memmap2`),
//! - releases the Python GIL and gathers ONLY the requested node/element rows in
//!   parallel across all CPU cores (`rayon`) with zero HDF5 lock contention,
//! - performs MPI boundary-node reduction (`avg`, `sum`, `overwrite`) directly in Rust,
//! - computes low-RAM single-pass streaming envelopes without materializing full
//!   `(n_steps, n_nodes, n_comp)` tensors in RAM, and
//! - provides parallel trapezoidal hysteretic energy & inter-story drift kernels.

use memmap2::{Mmap, MmapOptions};
use numpy::ndarray::{Array1, Array2, Array3, ArrayD, IxDyn};
use numpy::{IntoPyArray, PyArray1, PyArray2, PyArray3, PyArrayDyn, PyReadonlyArray1, PyReadonlyArrayDyn, PyUntypedArrayMethods};
use pyo3::exceptions::{PyIOError, PyValueError};
use pyo3::prelude::*;
use rayon::prelude::*;
use std::fs::File;
use std::sync::Arc;

/// Reusable read-only memory-mapped file handle owned by `MPCOReader`.
/// Eliminates repeated `open()` + `mmap()` syscalls across queries; call `.close()`
/// to deterministically unmap (important on Windows before deleting temporary files).
#[pyclass]
struct MappedFile {
    mmap: Option<Arc<Mmap>>,
    len: usize,
}

#[pymethods]
impl MappedFile {
    #[new]
    fn new(path: &str) -> PyResult<Self> {
        let mm = open_mmap_readonly(path)?;
        let len = mm.len();
        Ok(Self {
            mmap: Some(Arc::new(mm)),
            len,
        })
    }

    fn close(&mut self) {
        self.mmap = None;
    }

    #[getter]
    fn size(&self) -> usize {
        self.len
    }
}

impl MappedFile {
    fn get_arc(&self) -> PyResult<Arc<Mmap>> {
        self.mmap
            .as_ref()
            .map(Arc::clone)
            .ok_or_else(|| PyValueError::new_err("MappedFile is closed"))
    }
}

#[inline(always)]
fn read_elem_le(bytes: &[u8], byte_pos: usize, is_f32: bool) -> f64 {
    if is_f32 {
        let arr: [u8; 4] = [
            bytes[byte_pos],
            bytes[byte_pos + 1],
            bytes[byte_pos + 2],
            bytes[byte_pos + 3],
        ];
        f32::from_le_bytes(arr) as f64
    } else {
        let arr: [u8; 8] = [
            bytes[byte_pos],
            bytes[byte_pos + 1],
            bytes[byte_pos + 2],
            bytes[byte_pos + 3],
            bytes[byte_pos + 4],
            bytes[byte_pos + 5],
            bytes[byte_pos + 6],
            bytes[byte_pos + 7],
        ];
        f64::from_le_bytes(arr)
    }
}

fn open_mmap_readonly(path: &str) -> PyResult<Mmap> {
    let file = File::open(path)
        .map_err(|e| PyIOError::new_err(format!("Failed to open '{}': {}", path, e)))?;
    // SAFETY: We only read closed `.mpco` post-processing files read-only and
    // validate every byte offset against `mmap.len()` before indexing.
    unsafe { MmapOptions::new().map(&file) }
        .map_err(|e| PyIOError::new_err(format!("Failed to mmap '{}': {}", path, e)))
}

#[derive(Clone, Copy, PartialEq, Eq)]
enum ReduceOp {
    Avg,
    Sum,
    Overwrite,
}

impl ReduceOp {
    fn parse(s: &str) -> PyResult<Self> {
        match s {
            "avg" => Ok(ReduceOp::Avg),
            "sum" => Ok(ReduceOp::Sum),
            "overwrite" => Ok(ReduceOp::Overwrite),
            other => Err(PyValueError::new_err(format!(
                "reduce_op must be 'avg', 'sum', or 'overwrite', got '{}'",
                other
            ))),
        }
    }
}

struct PartPlan {
    mmap: Arc<Mmap>,
    offsets: Vec<i64>,
    #[allow(dead_code)]
    n_rows: Vec<usize>,
    src_rows: Vec<usize>,
    out_cols: Vec<usize>,
    /// Maps global step index `0..n_total_steps` -> local step index (`usize::MAX` if absent).
    global_to_local_step: Vec<usize>,
}

/// Read selected rows across `n_steps` from a single `.mpco` file via `mmap` + `rayon`.
///
/// Returns a contiguous `float64` NumPy array of shape `(n_steps, len(src_rows), n_comp)`.
#[pyfunction]
#[pyo3(signature = (path, offsets, n_rows, n_comp, src_rows, is_f32=false, parallel=true))]
fn read_steps_mmap<'py>(
    py: Python<'py>,
    path: &str,
    offsets: PyReadonlyArray1<'py, i64>,
    n_rows: PyReadonlyArray1<'py, i64>,
    n_comp: usize,
    src_rows: PyReadonlyArray1<'py, i64>,
    is_f32: bool,
    parallel: bool,
) -> PyResult<Bound<'py, PyArray3<f64>>> {
    let offsets_s = offsets.as_slice()?;
    let n_rows_s = n_rows.as_slice()?;
    let src_rows_s = src_rows.as_slice()?;

    let n_steps = offsets_s.len();
    let n_sel = src_rows_s.len();
    if n_rows_s.len() != n_steps {
        return Err(PyValueError::new_err("n_rows length must match offsets length"));
    }
    if n_comp == 0 {
        return Err(PyValueError::new_err("n_comp must be >= 1"));
    }

    if n_steps == 0 || n_sel == 0 {
        let arr = Array3::<f64>::zeros((n_steps, n_sel, n_comp));
        return Ok(arr.into_pyarray(py));
    }

    let itemsize: usize = if is_f32 { 4 } else { 8 };
    let row_bytes = n_comp
        .checked_mul(itemsize)
        .ok_or_else(|| PyValueError::new_err("row_bytes overflow"))?;

    let mut src_usize = Vec::with_capacity(n_sel);
    for &r in src_rows_s {
        if r < 0 {
            return Err(PyValueError::new_err(format!("Negative src_row: {}", r)));
        }
        src_usize.push(r as usize);
    }

    let mmap = open_mmap_readonly(path)?;
    let mm_len = mmap.len();

    // Upfront bounds validation so the parallel hot loop never panics or checks OOB
    let mut step_offsets = Vec::with_capacity(n_steps);
    for (i, (&off, &nr)) in offsets_s.iter().zip(n_rows_s.iter()).enumerate() {
        if off < 0 || nr < 0 {
            return Err(PyValueError::new_err(format!(
                "Invalid offset/n_rows at step {}: off={}, nr={}",
                i, off, nr
            )));
        }
        let off_u = off as usize;
        let nr_u = nr as usize;
        let step_bytes = nr_u
            .checked_mul(row_bytes)
            .ok_or_else(|| PyValueError::new_err("step_bytes overflow"))?;
        if off_u.saturating_add(step_bytes) > mm_len {
            return Err(PyValueError::new_err(format!(
                "Dataset byte range exceeds file length at step {}",
                i
            )));
        }
        for &sr in &src_usize {
            if sr >= nr_u {
                return Err(PyValueError::new_err(format!(
                    "src_row {} out of bounds for n_rows {} at step {}",
                    sr, nr_u, i
                )));
            }
        }
        step_offsets.push(off_u);
    }

    let stride_out = n_sel * n_comp;
    let out_vec: Vec<f64> = py.allow_threads(|| {
        let bytes: &[u8] = &mmap;
        let mut out = vec![0.0_f64; n_steps * stride_out];

        let fill_step = |(si, step_slice): (usize, &mut [f64])| {
            let base = step_offsets[si];
            for (j, &sr) in src_usize.iter().enumerate() {
                let mut pos = base + sr * row_bytes;
                let dst_base = j * n_comp;
                for c in 0..n_comp {
                    step_slice[dst_base + c] = read_elem_le(bytes, pos, is_f32);
                    pos += itemsize;
                }
            }
        };

        if parallel && n_steps >= 16 {
            out.par_chunks_mut(stride_out).enumerate().for_each(fill_step);
        } else {
            out.chunks_mut(stride_out).enumerate().for_each(fill_step);
        }
        out
    });

    let arr = Array3::from_shape_vec((n_steps, n_sel, n_comp), out_vec)
        .map_err(|e| PyValueError::new_err(e.to_string()))?;
    Ok(arr.into_pyarray(py))
}

fn build_part_plans_from_mmaps<'py>(
    mmaps: Vec<Arc<Mmap>>,
    offsets_list: Vec<PyReadonlyArray1<'py, i64>>,
    n_rows_list: Vec<PyReadonlyArray1<'py, i64>>,
    n_comp: usize,
    src_rows_list: Vec<PyReadonlyArray1<'py, i64>>,
    out_cols_list: Vec<PyReadonlyArray1<'py, i64>>,
    step_row_maps_list: Vec<PyReadonlyArray1<'py, i64>>,
    n_total_steps: usize,
    n_total_tags: usize,
    is_f32: bool,
) -> PyResult<Vec<PartPlan>> {
    let n_parts = mmaps.len();
    if offsets_list.len() != n_parts
        || n_rows_list.len() != n_parts
        || src_rows_list.len() != n_parts
        || out_cols_list.len() != n_parts
        || step_row_maps_list.len() != n_parts
    {
        return Err(PyValueError::new_err(
            "All per-partition input lists must have identical length",
        ));
    }
    if n_comp == 0 {
        return Err(PyValueError::new_err("n_comp must be >= 1"));
    }

    let itemsize: usize = if is_f32 { 4 } else { 8 };
    let row_bytes = n_comp
        .checked_mul(itemsize)
        .ok_or_else(|| PyValueError::new_err("row_bytes overflow"))?;

    let mut plans = Vec::with_capacity(n_parts);
    for (pi, mmap) in mmaps.into_iter().enumerate() {
        let offs = offsets_list[pi].as_slice()?;
        let nrs = n_rows_list[pi].as_slice()?;
        let srcs = src_rows_list[pi].as_slice()?;
        let cols = out_cols_list[pi].as_slice()?;
        let smap = step_row_maps_list[pi].as_slice()?;

        if offs.len() != nrs.len() || offs.len() != smap.len() {
            return Err(PyValueError::new_err(format!(
                "Partition {} step metadata lengths mismatch",
                pi
            )));
        }
        if srcs.len() != cols.len() {
            return Err(PyValueError::new_err(format!(
                "Partition {} src_rows/out_cols length mismatch",
                pi
            )));
        }
        if srcs.is_empty() || offs.is_empty() {
            continue;
        }

        let mm_len = mmap.len();

        let mut src_u = Vec::with_capacity(srcs.len());
        let mut col_u = Vec::with_capacity(cols.len());
        for (&sr, &oc) in srcs.iter().zip(cols.iter()) {
            if sr < 0 || oc < 0 || (oc as usize) >= n_total_tags {
                return Err(PyValueError::new_err(format!(
                    "Partition {} invalid src_row={} or out_col={}",
                    pi, sr, oc
                )));
            }
            src_u.push(sr as usize);
            col_u.push(oc as usize);
        }

        let mut g2l = vec![usize::MAX; n_total_steps];
        let mut nr_u_vec = Vec::with_capacity(nrs.len());
        for (li, ((&off, &nr), &gs)) in offs.iter().zip(nrs.iter()).zip(smap.iter()).enumerate() {
            if off < 0 || nr < 0 {
                return Err(PyValueError::new_err(format!(
                    "Partition {} invalid offset/n_rows at local step {}",
                    pi, li
                )));
            }
            let nr_u = nr as usize;
            let end_byte = (off as usize).saturating_add(nr_u.saturating_mul(row_bytes));
            if end_byte > mm_len {
                return Err(PyValueError::new_err(format!(
                    "Partition {} step {} byte range exceeds mmap length",
                    pi, li
                )));
            }
            for &sr in &src_u {
                if sr >= nr_u {
                    return Err(PyValueError::new_err(format!(
                        "Partition {} src_row {} >= n_rows {}",
                        pi, sr, nr_u
                    )));
                }
            }
            if gs >= 0 && (gs as usize) < n_total_steps {
                g2l[gs as usize] = li;
            }
            nr_u_vec.push(nr_u);
        }

        plans.push(PartPlan {
            mmap,
            offsets: offs.to_vec(),
            n_rows: nr_u_vec,
            src_rows: src_u,
            out_cols: col_u,
            global_to_local_step: g2l,
        });
    }
    Ok(plans)
}

fn resolve_mmaps<'py>(
    files_or_paths: Vec<Bound<'py, PyAny>>,
) -> PyResult<Vec<Arc<Mmap>>> {
    let mut out = Vec::with_capacity(files_or_paths.len());
    for obj in files_or_paths {
        if let Ok(mf) = obj.extract::<PyRef<'py, MappedFile>>() {
            out.push(mf.get_arc()?);
        } else if let Ok(path) = obj.extract::<String>() {
            out.push(Arc::new(open_mmap_readonly(&path)?));
        } else {
            return Err(PyValueError::new_err(
                "file_paths entries must be str paths or MappedFile handles",
            ));
        }
    }
    Ok(out)
}

/// Read selected rows across ALL MPI partition `.part-*.mpco` files in ONE GIL-free `rayon` pass,
/// performing MPI boundary reduction (`"avg"`, `"sum"`, or `"overwrite"`) directly in Rust.
#[pyfunction]
#[pyo3(signature = (
    file_paths,
    offsets_list,
    n_rows_list,
    n_comp,
    src_rows_list,
    out_cols_list,
    step_row_maps_list,
    n_total_steps,
    n_total_tags,
    reduce_op="avg",
    is_f32=false
))]
#[allow(clippy::too_many_arguments)]
fn read_multipart_mmap<'py>(
    py: Python<'py>,
    file_paths: Vec<Bound<'py, PyAny>>,
    offsets_list: Vec<PyReadonlyArray1<'py, i64>>,
    n_rows_list: Vec<PyReadonlyArray1<'py, i64>>,
    n_comp: usize,
    src_rows_list: Vec<PyReadonlyArray1<'py, i64>>,
    out_cols_list: Vec<PyReadonlyArray1<'py, i64>>,
    step_row_maps_list: Vec<PyReadonlyArray1<'py, i64>>,
    n_total_steps: usize,
    n_total_tags: usize,
    reduce_op: &str,
    is_f32: bool,
) -> PyResult<Bound<'py, PyArray3<f64>>> {
    let op = ReduceOp::parse(reduce_op)?;
    if n_total_steps == 0 || n_total_tags == 0 {
        let arr = Array3::<f64>::zeros((n_total_steps, n_total_tags, n_comp));
        return Ok(arr.into_pyarray(py));
    }

    let mmaps = resolve_mmaps(file_paths)?;
    let plans = build_part_plans_from_mmaps(
        mmaps,
        offsets_list,
        n_rows_list,
        n_comp,
        src_rows_list,
        out_cols_list,
        step_row_maps_list,
        n_total_steps,
        n_total_tags,
        is_f32,
    )?;

    let itemsize: usize = if is_f32 { 4 } else { 8 };
    let row_bytes = n_comp * itemsize;
    let stride_step = n_total_tags * n_comp;

    let out_vec: Vec<f64> = py.allow_threads(|| {
        let mut out = vec![0.0_f64; n_total_steps * stride_step];

        // Parallelize across global time steps: each Rayon thread reuses a single
        // `counts` scratch buffer via `for_each_init` (zero per-step heap allocs)
        // and owns disjoint step slices (zero atomic contention).
        let process_step = |counts: &mut Vec<u32>, (gs, step_out): (usize, &mut [f64])| {
            counts.fill(0);
            for plan in &plans {
                let li = plan.global_to_local_step[gs];
                if li == usize::MAX {
                    continue;
                }
                let base = plan.offsets[li] as usize;
                let bytes: &[u8] = &plan.mmap;
                for (&sr, &oc) in plan.src_rows.iter().zip(plan.out_cols.iter()) {
                    let mut pos = base + sr * row_bytes;
                    let dst = oc * n_comp;
                    match op {
                        ReduceOp::Overwrite => {
                            for c in 0..n_comp {
                                step_out[dst + c] = read_elem_le(bytes, pos, is_f32);
                                pos += itemsize;
                            }
                            counts[oc] = 1;
                        }
                        ReduceOp::Avg | ReduceOp::Sum => {
                            for c in 0..n_comp {
                                step_out[dst + c] += read_elem_le(bytes, pos, is_f32);
                                pos += itemsize;
                            }
                            counts[oc] += 1;
                        }
                    }
                }
            }
            for (oc, &cnt) in counts.iter().enumerate() {
                let dst = oc * n_comp;
                if cnt == 0 {
                    for c in 0..n_comp {
                        step_out[dst + c] = f64::NAN;
                    }
                } else if op == ReduceOp::Avg && cnt > 1 {
                    let inv = 1.0 / (cnt as f64);
                    for c in 0..n_comp {
                        step_out[dst + c] *= inv;
                    }
                }
            }
        };

        if n_total_steps * stride_step >= 32_768 {
            out.par_chunks_mut(stride_step)
                .enumerate()
                .for_each_init(|| vec![0u32; n_total_tags], process_step);
        } else {
            let mut counts = vec![0u32; n_total_tags];
            for item in out.chunks_mut(stride_step).enumerate() {
                process_step(&mut counts, item);
            }
        }

        out
    });

    let arr = Array3::from_shape_vec((n_total_steps, n_total_tags, n_comp), out_vec)
        .map_err(|e| PyValueError::new_err(e.to_string()))?;
    Ok(arr.into_pyarray(py))
}

/// Low-RAM single-pass streaming envelope computation directly from `.mpco` / `.part-*.mpco` files.
///
/// Never allocates the full `(n_total_steps, n_total_tags, n_comp)` tensor in RAM!
/// Ideal for computing global peak envelopes across 50,000-500,000 nodes of multi-GB HPC models.
///
/// Returns `(vmax, vmin, abs_max, residual, idx_at_abs_max, nonfinite_count)` where each array
/// has shape `(n_total_tags, n_comp)`.
#[pyfunction]
#[pyo3(signature = (
    file_paths,
    offsets_list,
    n_rows_list,
    n_comp,
    src_rows_list,
    out_cols_list,
    step_row_maps_list,
    n_total_steps,
    n_total_tags,
    reduce_op="avg",
    is_f32=false
))]
#[allow(clippy::too_many_arguments, clippy::type_complexity)]
fn envelopes_mmap_multipart<'py>(
    py: Python<'py>,
    file_paths: Vec<Bound<'py, PyAny>>,
    offsets_list: Vec<PyReadonlyArray1<'py, i64>>,
    n_rows_list: Vec<PyReadonlyArray1<'py, i64>>,
    n_comp: usize,
    src_rows_list: Vec<PyReadonlyArray1<'py, i64>>,
    out_cols_list: Vec<PyReadonlyArray1<'py, i64>>,
    step_row_maps_list: Vec<PyReadonlyArray1<'py, i64>>,
    n_total_steps: usize,
    n_total_tags: usize,
    reduce_op: &str,
    is_f32: bool,
) -> PyResult<(
    Bound<'py, PyArray2<f64>>,
    Bound<'py, PyArray2<f64>>,
    Bound<'py, PyArray2<f64>>,
    Bound<'py, PyArray2<f64>>,
    Bound<'py, PyArray2<i64>>,
    usize,
)> {
    let op = ReduceOp::parse(reduce_op)?;
    if n_total_steps == 0 || n_total_tags == 0 {
        return Err(PyValueError::new_err(
            "envelopes_mmap_multipart requires non-empty steps and tags",
        ));
    }

    let mmaps = resolve_mmaps(file_paths)?;
    let plans = build_part_plans_from_mmaps(
        mmaps,
        offsets_list,
        n_rows_list,
        n_comp,
        src_rows_list,
        out_cols_list,
        step_row_maps_list,
        n_total_steps,
        n_total_tags,
        is_f32,
    )?;

    let itemsize: usize = if is_f32 { 4 } else { 8 };
    let row_bytes = n_comp * itemsize;
    let m = n_total_tags * n_comp;

    // Chunk steps across rayon threads and merge compact per-chunk envelope accumulators.
    struct EnvAcc {
        vmax: Vec<f64>,
        vmin: Vec<f64>,
        abs_max: Vec<f64>,
        idx_abs: Vec<i64>,
        nonfinite: usize,
    }

    let (acc, residual) = py.allow_threads(|| {
        let n_threads = rayon::current_num_threads().max(1);
        let chunk_steps = ((n_total_steps + n_threads - 1) / n_threads).max(1);
        let step_ranges: Vec<(usize, usize)> = (0..n_total_steps)
            .step_by(chunk_steps)
            .map(|s| (s, (s + chunk_steps).min(n_total_steps)))
            .collect();

        let eval_step = |gs: usize, step_buf: &mut [f64], counts: &mut [u32]| {
            step_buf.fill(0.0);
            counts.fill(0);
            for plan in &plans {
                let li = plan.global_to_local_step[gs];
                if li == usize::MAX {
                    continue;
                }
                let base = plan.offsets[li] as usize;
                let bytes: &[u8] = &plan.mmap;
                for (&sr, &oc) in plan.src_rows.iter().zip(plan.out_cols.iter()) {
                    let mut pos = base + sr * row_bytes;
                    let dst = oc * n_comp;
                    match op {
                        ReduceOp::Overwrite => {
                            for c in 0..n_comp {
                                step_buf[dst + c] = read_elem_le(bytes, pos, is_f32);
                                pos += itemsize;
                            }
                            counts[oc] = 1;
                        }
                        ReduceOp::Avg | ReduceOp::Sum => {
                            for c in 0..n_comp {
                                step_buf[dst + c] += read_elem_le(bytes, pos, is_f32);
                                pos += itemsize;
                            }
                            counts[oc] += 1;
                        }
                    }
                }
            }
            for (oc, &cnt) in counts.iter().enumerate() {
                let dst = oc * n_comp;
                if cnt == 0 {
                    for c in 0..n_comp {
                        step_buf[dst + c] = f64::NAN;
                    }
                } else if op == ReduceOp::Avg && cnt > 1 {
                    let inv = 1.0 / (cnt as f64);
                    for c in 0..n_comp {
                        step_buf[dst + c] *= inv;
                    }
                }
            }
        };

        let merged = step_ranges
            .into_par_iter()
            .map(|(s0, s1)| {
                let mut vmax = vec![f64::NEG_INFINITY; m];
                let mut vmin = vec![f64::INFINITY; m];
                let mut abs_max = vec![-1.0_f64; m];
                let mut idx_abs = vec![0_i64; m];
                let mut nonfinite = 0usize;
                let mut step_buf = vec![0.0_f64; m];
                let mut counts = vec![0u32; n_total_tags];

                for gs in s0..s1 {
                    eval_step(gs, &mut step_buf, &mut counts);
                    for i in 0..m {
                        let v = step_buf[i];
                        if v.is_finite() {
                            if v > vmax[i] {
                                vmax[i] = v;
                            }
                            if v < vmin[i] {
                                vmin[i] = v;
                            }
                            let av = v.abs();
                            if av > abs_max[i] {
                                abs_max[i] = av;
                                idx_abs[i] = gs as i64;
                            }
                        } else {
                            nonfinite += 1;
                        }
                    }
                }
                EnvAcc {
                    vmax,
                    vmin,
                    abs_max,
                    idx_abs,
                    nonfinite,
                }
            })
            .reduce(
                || EnvAcc {
                    vmax: vec![f64::NEG_INFINITY; m],
                    vmin: vec![f64::INFINITY; m],
                    abs_max: vec![-1.0_f64; m],
                    idx_abs: vec![0_i64; m],
                    nonfinite: 0,
                },
                |mut a, b| {
                    for i in 0..m {
                        if b.vmax[i] > a.vmax[i] {
                            a.vmax[i] = b.vmax[i];
                        }
                        if b.vmin[i] < a.vmin[i] {
                            a.vmin[i] = b.vmin[i];
                        }
                        // Deterministic tie-breaking: earliest global step wins (matches np.argmax)
                        if b.abs_max[i] > a.abs_max[i]
                            || (b.abs_max[i] == a.abs_max[i]
                                && b.abs_max[i] >= 0.0
                                && b.idx_abs[i] < a.idx_abs[i])
                        {
                            a.abs_max[i] = b.abs_max[i];
                            a.idx_abs[i] = b.idx_abs[i];
                        }
                    }
                    a.nonfinite += b.nonfinite;
                    a
                },
            );

        // Evaluate final step for residual
        let mut residual = vec![0.0_f64; m];
        let mut counts = vec![0u32; n_total_tags];
        eval_step(n_total_steps - 1, &mut residual, &mut counts);

        let mut acc = merged;
        for i in 0..m {
            if acc.abs_max[i] < 0.0 {
                acc.vmax[i] = f64::NAN;
                acc.vmin[i] = f64::NAN;
                acc.abs_max[i] = f64::NAN;
                acc.idx_abs[i] = 0;
            }
        }
        (acc, residual)
    });

    let shape = (n_total_tags, n_comp);
    let a_max = Array2::from_shape_vec(shape, acc.vmax)
        .map_err(|e| PyValueError::new_err(e.to_string()))?;
    let a_min = Array2::from_shape_vec(shape, acc.vmin)
        .map_err(|e| PyValueError::new_err(e.to_string()))?;
    let a_abs = Array2::from_shape_vec(shape, acc.abs_max)
        .map_err(|e| PyValueError::new_err(e.to_string()))?;
    let a_res = Array2::from_shape_vec(shape, residual)
        .map_err(|e| PyValueError::new_err(e.to_string()))?;
    let a_idx = Array2::from_shape_vec(shape, acc.idx_abs)
        .map_err(|e| PyValueError::new_err(e.to_string()))?;

    Ok((
        a_max.into_pyarray(py),
        a_min.into_pyarray(py),
        a_abs.into_pyarray(py),
        a_res.into_pyarray(py),
        a_idx.into_pyarray(py),
        acc.nonfinite,
    ))
}

/// Parallel Rust trapezoidal hysteretic energy kernel: `E_h(t) = integral F du`.
///
/// Supports contiguous `float64` arrays of shape `(n_steps,)`, `(n_steps, n_items)`,
/// or `(n_steps, n_items, n_dof)`. When `sum_components=True` on 3D arrays, sums work
/// over the last axis (`n_dof`) to produce `(n_steps, n_items)`.
///
/// Returns `(cumulative, incremental, total, peak, nonfinite_count)`.
#[pyfunction]
#[pyo3(signature = (force, disp, sum_components=true))]
#[allow(clippy::type_complexity)]
fn hysteretic_energy_f64<'py>(
    py: Python<'py>,
    force: PyReadonlyArrayDyn<'py, f64>,
    disp: PyReadonlyArrayDyn<'py, f64>,
    sum_components: bool,
) -> PyResult<(
    Bound<'py, PyArrayDyn<f64>>,
    Bound<'py, PyArrayDyn<f64>>,
    Bound<'py, PyArrayDyn<f64>>,
    Bound<'py, PyArrayDyn<f64>>,
    usize,
)> {
    let f_shape = force.shape().to_vec();
    let u_shape = disp.shape().to_vec();
    if f_shape != u_shape {
        return Err(PyValueError::new_err(format!(
            "force shape {:?} and disp shape {:?} must match",
            f_shape, u_shape
        )));
    }
    if f_shape.is_empty() || f_shape[0] < 2 {
        return Err(PyValueError::new_err(
            "force and disp must have at least 2 time steps along axis 0",
        ));
    }

    let f_slice = force.as_slice().map_err(|_| {
        PyValueError::new_err("force must be a C-contiguous float64 array (call np.ascontiguousarray)")
    })?;
    let u_slice = disp.as_slice().map_err(|_| {
        PyValueError::new_err("disp must be a C-contiguous float64 array (call np.ascontiguousarray)")
    })?;

    let n_steps = f_shape[0];
    let reduce_last = sum_components && f_shape.len() >= 3;
    let n_dof: usize = if reduce_last { *f_shape.last().unwrap() } else { 1 };
    let out_tail: Vec<usize> = if reduce_last {
        f_shape[1..f_shape.len() - 1].to_vec()
    } else {
        f_shape[1..].to_vec()
    };
    let n_items: usize = out_tail.iter().copied().product::<usize>().max(1);
    let in_stride = n_items * n_dof;

    let (cum_vec, inc_vec, tot_vec, peak_vec, nonfinite) = py.allow_threads(|| {
        let nonfinite: usize = f_slice
            .par_iter()
            .zip(u_slice.par_iter())
            .filter(|(&fv, &uv)| !(fv.is_finite() && uv.is_finite()))
            .count();

        let mut inc = vec![0.0_f64; (n_steps - 1) * n_items];
        inc.par_chunks_mut(n_items)
            .enumerate()
            .for_each(|(si, inc_row)| {
                let row0 = si * in_stride;
                let row1 = (si + 1) * in_stride;
                if n_dof == 1 {
                    for k in 0..n_items {
                        let f0 = f_slice[row0 + k];
                        let f1 = f_slice[row1 + k];
                        let u0 = u_slice[row0 + k];
                        let u1 = u_slice[row1 + k];
                        inc_row[k] = 0.5 * (f0 + f1) * (u1 - u0);
                    }
                } else {
                    for k in 0..n_items {
                        let base0 = row0 + k * n_dof;
                        let base1 = row1 + k * n_dof;
                        let mut acc = 0.0_f64;
                        for d in 0..n_dof {
                            let f0 = f_slice[base0 + d];
                            let f1 = f_slice[base1 + d];
                            let u0 = u_slice[base0 + d];
                            let u1 = u_slice[base1 + d];
                            acc += 0.5 * (f0 + f1) * (u1 - u0);
                        }
                        inc_row[k] = acc;
                    }
                }
            });

        // Prefix sum per item across time (sequential in time, SIMD/vectorizable across n_items)
        let mut cum = vec![0.0_f64; n_steps * n_items];
        let mut peak = vec![0.0_f64; n_items];
        for si in 0..(n_steps - 1) {
            let prev_off = si * n_items;
            let cur_off = (si + 1) * n_items;
            let inc_off = si * n_items;
            for k in 0..n_items {
                let v = cum[prev_off + k] + inc[inc_off + k];
                cum[cur_off + k] = v;
                if v.is_finite() && v > peak[k] {
                    peak[k] = v;
                }
            }
        }
        let tot = cum[(n_steps - 1) * n_items..n_steps * n_items].to_vec();
        (cum, inc, tot, peak, nonfinite)
    });

    let mut cum_shape = vec![n_steps];
    cum_shape.extend_from_slice(&out_tail);
    let mut inc_shape = vec![n_steps - 1];
    inc_shape.extend_from_slice(&out_tail);

    let a_cum = ArrayD::from_shape_vec(IxDyn(&cum_shape), cum_vec)
        .map_err(|e| PyValueError::new_err(e.to_string()))?;
    let a_inc = ArrayD::from_shape_vec(IxDyn(&inc_shape), inc_vec)
        .map_err(|e| PyValueError::new_err(e.to_string()))?;
    let a_tot = ArrayD::from_shape_vec(IxDyn(&out_tail), tot_vec)
        .map_err(|e| PyValueError::new_err(e.to_string()))?;
    let a_peak = ArrayD::from_shape_vec(IxDyn(&out_tail), peak_vec)
        .map_err(|e| PyValueError::new_err(e.to_string()))?;

    Ok((
        a_cum.into_pyarray(py),
        a_inc.into_pyarray(py),
        a_tot.into_pyarray(py),
        a_peak.into_pyarray(py),
        nonfinite,
    ))
}

/// Parallel Rust multi-story inter-story drift + peak/residual envelope kernel.
///
/// `disp` has C-contiguous shape `(n_steps, n_nodes, n_comp)`.
/// Returns `(drifts, peak_abs_drift, idx_at_abs_max, residual_drift)`.
#[pyfunction]
#[allow(clippy::type_complexity)]
fn interstory_drifts_f64<'py>(
    py: Python<'py>,
    disp: PyReadonlyArrayDyn<'py, f64>,
    bot_cols: PyReadonlyArray1<'py, i64>,
    top_cols: PyReadonlyArray1<'py, i64>,
    heights: PyReadonlyArray1<'py, f64>,
    comp_indices: PyReadonlyArray1<'py, i64>,
) -> PyResult<(
    Bound<'py, PyArray2<f64>>,
    Bound<'py, PyArray1<f64>>,
    Bound<'py, PyArray1<i64>>,
    Bound<'py, PyArray1<f64>>,
)> {
    let shape = disp.shape();
    if shape.len() != 3 {
        return Err(PyValueError::new_err("disp must be 3D (n_steps, n_nodes, n_comp)"));
    }
    let (n_steps, n_nodes, n_comp) = (shape[0], shape[1], shape[2]);
    let disp_s = disp
        .as_slice()
        .map_err(|_| PyValueError::new_err("disp must be C-contiguous float64"))?;
    let bots = bot_cols.as_slice()?;
    let tops = top_cols.as_slice()?;
    let hs = heights.as_slice()?;
    let comps = comp_indices.as_slice()?;
    let n_stories = bots.len();
    if tops.len() != n_stories || hs.len() != n_stories || comps.len() != n_stories {
        return Err(PyValueError::new_err("Story spec arrays must have equal length"));
    }

    let mut specs = Vec::with_capacity(n_stories);
    for s in 0..n_stories {
        if bots[s] < 0
            || tops[s] < 0
            || comps[s] < 0
            || (bots[s] as usize) >= n_nodes
            || (tops[s] as usize) >= n_nodes
            || (comps[s] as usize) >= n_comp
            || hs[s] <= 0.0
        {
            return Err(PyValueError::new_err(format!("Invalid story spec at index {}", s)));
        }
        specs.push((
            bots[s] as usize * n_comp + comps[s] as usize,
            tops[s] as usize * n_comp + comps[s] as usize,
            1.0 / hs[s],
        ));
    }

    let step_stride = n_nodes * n_comp;
    let (drifts_vec, peak_vec, idx_vec, res_vec) = py.allow_threads(|| {
        let mut drifts = vec![0.0_f64; n_steps * n_stories];
        drifts
            .par_chunks_mut(n_stories)
            .enumerate()
            .for_each(|(si, row)| {
                let base = si * step_stride;
                for (k, &(b_off, t_off, inv_h)) in specs.iter().enumerate() {
                    row[k] = (disp_s[base + t_off] - disp_s[base + b_off]) * inv_h;
                }
            });

        let mut peak = vec![f64::NAN; n_stories];
        let mut idx_max = vec![0_i64; n_stories];
        let mut res = vec![f64::NAN; n_stories];
        for k in 0..n_stories {
            let mut best = -1.0_f64;
            let mut best_i = 0_i64;
            for si in 0..n_steps {
                let v = drifts[si * n_stories + k];
                if v.is_finite() {
                    let av = v.abs();
                    if av > best {
                        best = av;
                        best_i = si as i64;
                    }
                }
            }
            if best >= 0.0 {
                peak[k] = best;
                idx_max[k] = best_i;
            }
            if n_steps > 0 {
                res[k] = drifts[(n_steps - 1) * n_stories + k];
            }
        }
        (drifts, peak, idx_max, res)
    });

    let a_drifts = Array2::from_shape_vec((n_steps, n_stories), drifts_vec)
        .map_err(|e| PyValueError::new_err(e.to_string()))?;
    Ok((
        a_drifts.into_pyarray(py),
        Array1::from_vec(peak_vec).into_pyarray(py),
        Array1::from_vec(idx_vec).into_pyarray(py),
        Array1::from_vec(res_vec).into_pyarray(py),
    ))
}

/// Return the number of Rayon worker threads available to `mpco_fast`.
#[pyfunction]
fn num_threads() -> usize {
    rayon::current_num_threads()
}

#[pymodule]
fn mpco_fast(m: &Bound<'_, PyModule>) -> PyResult<()> {
    m.add("__version__", env!("CARGO_PKG_VERSION"))?;
    m.add_class::<MappedFile>()?;
    m.add_function(wrap_pyfunction!(num_threads, m)?)?;
    m.add_function(wrap_pyfunction!(read_steps_mmap, m)?)?;
    m.add_function(wrap_pyfunction!(read_multipart_mmap, m)?)?;
    m.add_function(wrap_pyfunction!(envelopes_mmap_multipart, m)?)?;
    m.add_function(wrap_pyfunction!(hysteretic_energy_f64, m)?)?;
    m.add_function(wrap_pyfunction!(interstory_drifts_f64, m)?)?;
    Ok(())
}
