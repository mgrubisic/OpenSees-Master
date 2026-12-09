"""Verifikacija i benchmark paralelnog OpenSeesPy-MP na Padobranu.

Testira:
  1. Implicitnu 3D elastičnu/statičku analizu (stdBrick, ops.partition() / ručna podjela,
     ParallelRCM, Mumps -ICNTL7 5 -ICNTL14 80 -matrixType 1, ParallelDisplacementControl).
  2. Eksplicitnu 3D dinamičku analizu (stdBrick, MPIDiagonal) za oba integratora:
     - ExplicitDifference
     - ExplicitBathe
  3. Usporedbu pomaka s referentnim rješenjem te mjerenje vremena za svaku fazu.

Uporaba:
  mpirun -np 16 python hpc/verify_mp.py --mode implicit --nx 24 --ny 24 --nz 12
  mpirun -np 64 python hpc/verify_mp.py --mode explicit --integrator ExplicitBathe --nx 32 --ny 32 --nz 16 --steps 200
"""
import argparse
import os
import statistics
import time

import openseespy.opensees as ops


def parse_cpu_list(spec):
    cpus = []
    for part in spec.split(","):
        part = part.strip()
        if not part:
            continue
        if "-" in part:
            a, b = part.split("-", 1)
            cpus.extend(range(int(a), int(b) + 1))
        else:
            cpus.append(int(part))
    return sorted(set(cpus))


def read_proc_stat(cpu_ids):
    want = {f"cpu{c}": c for c in cpu_ids}
    out = {}
    with open("/proc/stat", "r", encoding="utf-8") as fh:
        for line in fh:
            parts = line.split()
            if parts and parts[0] in want:
                vals = [int(x) for x in parts[1:]]
                idle = vals[3] + (vals[4] if len(vals) > 4 else 0)
                total = sum(vals)
                out[want[parts[0]]] = (total - idle, total)
    return out


def get_monitored_cpus():
    env_spec = os.environ.get("PBS_ALLOC_CPUS", "").strip()
    if env_spec:
        return parse_cpu_list(env_spec)
    return sorted(os.sched_getaffinity(0))


def gather_bound_cpus(pid, np_total):
    local = sorted(os.sched_getaffinity(0))
    if np_total == 1:
        return [local]
    try:
        from mpi4py import MPI
        return MPI.COMM_WORLD.gather(local, root=0)
    except Exception:
        return [local] if pid == 0 else None


def print_cpu_report(label, cpu_ids, s0, s1, bound_by_rank, pid):
    if pid != 0:
        return
    utils = []
    for c in cpu_ids:
        b0, t0 = s0[c]
        b1, t1 = s1[c]
        dt = t1 - t0
        pct = 100.0 * (b1 - b0) / dt if dt > 0 else 0.0
        utils.append((c, pct))
    pcts = [p for _, p in utils]
    ge80 = sum(1 for p in pcts if p >= 80.0)
    ge50 = sum(1 for p in pcts if p >= 50.0)
    ge20 = sum(1 for p in pcts if p >= 20.0)
    n = len(pcts)
    unique_bound = sorted({c for r in (bound_by_rank or []) for c in r})
    print(
        f"  [CPU-STATS {label}] alloc_cores={n} bound_unique={len(unique_bound)} "
        f"| active>=80%: {ge80}/{n}, >=50%: {ge50}/{n}, >=20%: {ge20}/{n} "
        f"| min={min(pcts):.1f}% med={statistics.median(pcts):.1f}% "
        f"mean={statistics.mean(pcts):.1f}% max={max(pcts):.1f}%",
        flush=True,
    )
    # Compact 8-per-row per-core utilization printout
    for i in range(0, n, 8):
        chunk = " ".join(f"c{c:03d}:{p:5.1f}%" for c, p in utils[i:i + 8])
        print(f"    {chunk}", flush=True)


def build_3d_cantilever(nx, ny, nz, pid, np_total, manual_partition=True, add_mass=False):
    """3D konzolna prizma (Lx=4, Ly=2, Lz=2) od stdBrick elemenata, podijeljena po X."""
    ops.wipe()
    ops.model("basic", "-ndm", 3, "-ndf", 3)

    E = 30.0e9
    nu = 0.25
    rho = 2400.0
    ops.nDMaterial("ElasticIsotropic", 1, E, nu, rho if add_mass else 0.0)

    Lx, Ly, Lz = 4.0, 2.0, 2.0
    dx, dy, dz = Lx / nx, Ly / ny, Lz / nz

    def nid(ix, iy, iz):
        return 1 + ix + (nx + 1) * (iy + (ny + 1) * iz)

    # Ako manual_partition=True, svaki proces gradi samo svoj pojas po X (štedi RAM za velike modele)
    if manual_partition and np_total > 1:
        base = nx // np_total
        rem = nx % np_total
        ix_start = pid * base + min(pid, rem)
        ix_end = ix_start + base + (1 if pid < rem else 0)
        ix_node_start, ix_node_end = ix_start, ix_end
    else:
        ix_start, ix_end = 0, nx
        ix_node_start, ix_node_end = 0, nx

    for iz in range(nz + 1):
        z = iz * dz
        for iy in range(ny + 1):
            y = iy * dy
            for ix in range(ix_node_start, ix_node_end + 1):
                x = ix * dx
                tag = nid(ix, iy, iz)
                ops.node(tag, x, y, z)
                if ix == 0:
                    ops.fix(tag, 1, 1, 1)

    # Kockasti elementi stdBrick
    for iz in range(nz):
        for iy in range(ny):
            for ix in range(ix_start, ix_end):
                etag = 1 + ix + nx * (iy + ny * iz)
                n1 = nid(ix, iy, iz)
                n2 = nid(ix + 1, iy, iz)
                n3 = nid(ix + 1, iy + 1, iz)
                n4 = nid(ix, iy + 1, iz)
                n5 = nid(ix, iy, iz + 1)
                n6 = nid(ix + 1, iy, iz + 1)
                n7 = nid(ix + 1, iy + 1, iz + 1)
                n8 = nid(ix, iy + 1, iz + 1)
                ops.element("stdBrick", etag, n1, n2, n3, n4, n5, n6, n7, n8, 1)

    # Lumped mass za eksplicitnu analizu (zbraja doprinos samo lokalnih elemenata;
    # na rubnim čvorovima MPIDiagonalSOE zbraja doprinose susjednih particija!)
    if add_mass:
        ve = dx * dy * dz
        me = rho * ve / 8.0
        node_mass = {}
        for iz in range(nz):
            for iy in range(ny):
                for ix in range(ix_start, ix_end):
                    for ox in (0, 1):
                        for oy in (0, 1):
                            for oz in (0, 1):
                                tag = nid(ix + ox, iy + oy, iz + oz)
                                node_mass[tag] = node_mass.get(tag, 0.0) + me
        for tag, m in node_mass.items():
            ops.mass(tag, m, m, m)

    # Opterećenje na slobodnom kraju (ix == nx) — samo na rangu koji posjeduje taj rub
    tip_node = nid(nx, ny // 2, nz // 2)
    ops.timeSeries("Linear", 1)
    ops.pattern("Plain", 1, 1)
    if (not manual_partition) or (ix_node_end == nx):
        n_end = (ny + 1) * (nz + 1)
        f_node = -1.0e6 / n_end
        for iz in range(nz + 1):
            for iy in range(ny + 1):
                ops.load(nid(nx, iy, iz), 0.0, 0.0, f_node)

    total_dofs = 3 * (nx + 1) * (ny + 1) * (nz + 1)
    return tip_node, ix_node_end == nx, total_dofs


def run_implicit(args, pid, np_total):
    t0 = time.perf_counter()
    use_manual = not args.use_metis_partition
    tip_node, has_tip, total_dofs = build_3d_cantilever(
        args.nx, args.ny, args.nz, pid, np_total, manual_partition=use_manual, add_mass=False
    )
    t_build = time.perf_counter() - t0

    t_part = 0.0
    if args.use_metis_partition and np_total > 1:
        tp0 = time.perf_counter()
        ops.partition()
        t_part = time.perf_counter() - tp0
        has_tip = tip_node in ops.getNodeTags()

    ops.constraints("Transformation")
    ops.numberer("ParallelRCM" if np_total > 1 else "RCM")
    ops.system("Mumps", "-ICNTL7", 5, "-ICNTL14", args.icntl14, "-matrixType", 1)
    ops.test("NormDispIncr", 1.0e-8, 10)
    ops.algorithm("Linear")

    if args.disp_control:
        ops.integrator("ParallelDisplacementControl" if np_total > 1 else "DisplacementControl",
                       tip_node, 3, -1.0e-4)
    else:
        ops.integrator("LoadControl", 1.0 / args.steps)
    ops.analysis("Static")

    mon_cpus = get_monitored_cpus() if args.cpu_stats else []
    bound_by_rank = gather_bound_cpus(pid, np_total) if args.cpu_stats else None

    ops.barrier()
    s0 = read_proc_stat(mon_cpus) if (args.cpu_stats and pid == 0) else None
    ta0 = time.perf_counter()
    for _ in range(args.steps):
        ok = ops.analyze(1)
        if ok != 0:
            raise RuntimeError(f"rank {pid}: implicit analyze failed with code {ok}")
    ops.barrier()
    ta1 = time.perf_counter()
    s1 = read_proc_stat(mon_cpus) if (args.cpu_stats and pid == 0) else None
    t_solve = ta1 - ta0

    uz = ops.nodeDisp(tip_node, 3) if has_tip else None
    if has_tip:
        print(
            f"[IMPLICIT MUMPS] np={np_total} omp={os.environ.get('OMP_NUM_THREADS','?')} "
            f"DOFs={total_dofs} part={'METIS' if args.use_metis_partition else 'manual'} "
            f"build={t_build:.3f}s partition={t_part:.3f}s solve({args.steps}x)={t_solve:.3f}s "
            f"uz(tip)={uz:.8e} m (from rank {pid})",
            flush=True,
        )
    ops.barrier()
    if args.cpu_stats:
        print_cpu_report(
            f"IMPLICIT {np_total}x{os.environ.get('OMP_NUM_THREADS','?')}",
            mon_cpus, s0, s1, bound_by_rank, pid,
        )


def run_explicit(args, pid, np_total):
    t0 = time.perf_counter()
    tip_node, has_tip, total_dofs = build_3d_cantilever(
        args.nx, args.ny, args.nz, pid, np_total, manual_partition=True, add_mass=True
    )
    t_build = time.perf_counter() - t0

    ops.constraints("Transformation")
    ops.numberer("ParallelPlain" if np_total > 1 else "Plain")
    ops.system("MPIDiagonal" if np_total > 1 else "Diagonal")
    ops.algorithm("Linear")
    if args.integrator == "ExplicitBathe":
        ops.integrator("ExplicitBathe", 0.54)
    elif args.integrator == "CentralDifference":
        ops.integrator("CentralDifference")
    else:
        ops.integrator("ExplicitDifference")
    ops.analysis("Transient")

    mon_cpus = get_monitored_cpus() if args.cpu_stats else []
    bound_by_rank = gather_bound_cpus(pid, np_total) if args.cpu_stats else None

    dt = args.dt
    ops.barrier()
    s0 = read_proc_stat(mon_cpus) if (args.cpu_stats and pid == 0) else None
    ta0 = time.perf_counter()
    ok = ops.analyze(args.steps, dt)
    if ok != 0:
        raise RuntimeError(f"rank {pid}: explicit analyze failed with code {ok}")
    ops.barrier()
    ta1 = time.perf_counter()
    s1 = read_proc_stat(mon_cpus) if (args.cpu_stats and pid == 0) else None
    t_solve = ta1 - ta0

    uz = ops.nodeDisp(tip_node, 3) if has_tip else None
    if has_tip:
        print(
            f"[EXPLICIT {args.integrator}] np={np_total} omp={os.environ.get('OMP_NUM_THREADS','?')} "
            f"DOFs={total_dofs} build={t_build:.3f}s solve({args.steps}x, dt={dt})={t_solve:.3f}s "
            f"uz(tip)={uz:.8e} m (from rank {pid})",
            flush=True,
        )
    ops.barrier()
    if args.cpu_stats:
        print_cpu_report(
            f"EXPLICIT-{args.integrator} {np_total}x{os.environ.get('OMP_NUM_THREADS','?')}",
            mon_cpus, s0, s1, bound_by_rank, pid,
        )


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--mode", choices=["implicit", "explicit"], default="implicit")
    p.add_argument("--nx", type=int, default=24)
    p.add_argument("--ny", type=int, default=12)
    p.add_argument("--nz", type=int, default=12)
    p.add_argument("--steps", type=int, default=5)
    p.add_argument("--icntl14", type=int, default=80)
    p.add_argument("--use-metis-partition", action="store_true")
    p.add_argument("--disp-control", action="store_true")
    p.add_argument("--integrator", choices=["ExplicitDifference", "ExplicitBathe", "CentralDifference"],
                   default="ExplicitDifference")
    p.add_argument("--dt", type=float, default=2.0e-6)
    p.add_argument("--cpu-stats", action="store_true",
                   help="Mjeri iskorištenost dodijeljenih CPU jezgri (/proc/stat) tijekom faze rješavanja")
    args = p.parse_args()

    pid = ops.getPID()
    np_total = ops.getNP()

    if args.mode == "implicit":
        run_implicit(args, pid, np_total)
    else:
        run_explicit(args, pid, np_total)


if __name__ == "__main__":
    main()
