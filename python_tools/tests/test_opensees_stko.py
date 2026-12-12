"""
End-to-end verification suite for opensees_stko against live OpenSeesPy.

Run directly:
    python python_tools/tests/test_opensees_stko.py
"""

from __future__ import annotations

import math
import os
import sys
import tempfile
import unittest

# Allow running without pip install
_REPO_PYTOOLS = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
if _REPO_PYTOOLS not in sys.path:
    sys.path.insert(0, _REPO_PYTOOLS)

import openseespy.opensees as ops

from opensees_stko import (
    AdaptiveConfig,
    AlgorithmSpec,
    AdaptiveDisplacementControl,
    AdaptiveLoadControl,
    AdaptiveTransient,
    EnergyBalanceData,
    EnergyBalanceTracker,
    EdpObserver,
    MonitorAxis,
    MonitorManager,
    HAS_RUST_BACKEND,
    MPCORecorderConfig,
    MPCOReader,
    mpco_fast_info,
    MPCOExportSpec,
    MPCOExportRun,
    MPCOParquetAnalytics,
    SafeModel,
    SafeModelError,
    StoryDriftDef,
    SuiteManifest,
    add_mpco_recorder,
    aggregate_suite,
    compute_base_shear,
    compute_drifts_polars,
    compute_envelopes,
    compute_envelopes_polars,
    compute_hysteretic_energy,
    compute_hysteretic_energy_polars,
    compute_ida_summary_polars,
    compute_interstory_drift,
    default_algorithm_fallbacks,
    discover_suite_runs,
    export_mpco_to_parquet,
    export_suite_to_parquet,
    format_suite_summary,
    join_and_compute_hysteretic_energy_polars,
    plot_suite_summary,
)
from opensees_stko.mpco_polars import cli_export
from opensees_stko.edp_monitor import nlth_edp_aggregate, edp_realtime


def _build_sdof(k=1000.0, m=10.0, fy=None, b=0.05):
    """Simple 1D SDOF oscillator (node 1 fixed, node 2 free with mass m)."""
    ops.wipe()
    ops.model("basic", "-ndm", 1, "-ndf", 1)
    ops.node(1, 0.0)
    ops.node(2, 0.0, "-mass", m)
    ops.fix(1, 1)
    if fy is None:
        ops.uniaxialMaterial("Elastic", 1, k)
    else:
        ops.uniaxialMaterial("Steel01", 1, fy, k, b)
    ops.element("zeroLength", 1, 1, 2, "-mat", 1, "-dir", 1)


class TestAdaptiveAndEnergyBalance(unittest.TestCase):
    def test_adaptive_load_control_static(self):
        _build_sdof(k=1000.0, m=10.0)
        ops.timeSeries("Linear", 1)
        ops.pattern("Plain", 1, 1)
        ops.load(2, 100.0)  # target u = 0.10

        ops.system("UmfPack")
        ops.numberer("Plain")
        ops.constraints("Plain")
        ops.test("NormDispIncr", 1.0e-10, 20)
        ops.algorithm("Newton")
        ops.analysis("Static")

        with tempfile.TemporaryDirectory() as tmp:
            ebal = EnergyBalanceTracker(
                ops,
                filepath=os.path.join(tmp, "static.ebal"),
                external_load_fn=lambda o, t: {2: [100.0 * t]},
            )
            monitors = MonitorManager(ops, out_dir=tmp)
            monitors.add_plot(
                "LoadDisp",
                x_axis=MonitorAxis("Displacement", nodes=[2], component="X"),
                y_axis=MonitorAxis("Reaction Force", nodes=[1], component="X", operation="Sum", scale=-1.0),
            )
            cfg = AdaptiveConfig(
                desired_iter=4,
                max_iter=20,
                max_factor=2.0,
                primary_algorithm=AlgorithmSpec("Newton"),
                fallback_algorithms=default_algorithm_fallbacks(),
                verbose=False,
            )
            solver = AdaptiveLoadControl(ops, total_duration=1.0, initial_num_incr=10, config=cfg)
            solver.add_hook(on_after=ebal)
            solver.add_hook(on_after=monitors)
            res = solver.run()
            ebal.close()
            monitors.close()

            self.assertTrue(res.converged)
            self.assertAlmostEqual(ops.nodeDisp(2, 1), 0.10, places=7)

            # Verify energy balance: W_in = 0.5 * 100 * 0.1 = 5.0, Strain = 5.0, Error ~ 0
            reader = EnergyBalanceData(os.path.join(tmp, "static.ebal"))
            reader.load()
            self.assertGreater(reader.rows(), 0)
            self.assertAlmostEqual(reader.column("Input")[-1], 5.0, places=4)
            self.assertAlmostEqual(reader.column("Strain")[-1], 5.0, places=4)
            self.assertLess(reader.max_abs_error_percent(), 0.05)

            # Verify STKO monitor outputs exist and match final state
            self.assertTrue(os.path.isfile(os.path.join(tmp, "LoadDisp.plt")))
            self.assertTrue(os.path.isfile(os.path.join(tmp, "STKO_monitor_statistics.stats")))
            self.assertTrue(os.path.isfile(os.path.join(tmp, "STKO_time_monitor.tim")))
            self.assertAlmostEqual(monitors.plots["LoadDisp"].x_values[-1], 0.10, places=6)
            self.assertAlmostEqual(monitors.plots["LoadDisp"].y_values[-1], 100.0, places=4)

    def test_adaptive_cyclic_displacement_control(self):
        _build_sdof(k=1000.0, m=10.0, fy=50.0, b=0.05)
        ops.timeSeries("Linear", 1)
        ops.pattern("Plain", 1, 1)
        ops.load(2, 1.0)

        ops.system("UmfPack")
        ops.numberer("Plain")
        ops.constraints("Plain")
        ops.test("NormDispIncr", 1.0e-10, 25)
        ops.algorithm("Newton")
        ops.analysis("Static")

        cfg = AdaptiveConfig(
            desired_iter=5,
            max_iter=25,
            primary_algorithm=AlgorithmSpec("Newton"),
            fallback_algorithms=default_algorithm_fallbacks(),
            verbose=False,
        )
        solver = AdaptiveDisplacementControl(
            ops,
            control_node=2,
            control_dof=1,
            target_disps=[0.0, 0.08, -0.08, 0.0],
            trial_disp_incr=0.01,
            config=cfg,
            record_history=True,
        )
        res = solver.run()
        self.assertTrue(res.converged)
        self.assertAlmostEqual(ops.nodeDisp(2, 1), 0.0, places=6)
        self.assertGreaterEqual(res.total_increments, 10)

    def test_adaptive_transient_energy_balance_and_edp_suite(self):
        # Build a tiny 2-record x 3-level IDA suite with real OpenSeesPy transient runs
        with tempfile.TemporaryDirectory() as suite_dir:
            manifest = SuiteManifest(suite_dir, method="ida")
            dt = 0.01
            dur = 2.0
            npts = int(dur / dt) + 1
            t_grid = [i * dt for i in range(npts)]
            base_records = [
                [math.sin(2.0 * math.pi * 1.5 * t) * math.exp(-0.4 * t) for t in t_grid],
                [math.sin(2.0 * math.pi * 2.2 * t) * math.exp(-0.3 * t) for t in t_grid],
            ]

            for rid, rec in enumerate(base_records):
                for li, im in enumerate((0.5, 2.0, 6.0)):
                    subdir = f"r{rid}_L{li}"
                    run_dir = os.path.join(suite_dir, subdir)
                    os.makedirs(run_dir, exist_ok=True)
                    manifest.add_run(
                        subdir, im=im, record_id=rid, level_index=li, set_name=f"rec{rid}"
                    )

                    _build_sdof(k=1000.0, m=10.0, fy=35.0, b=0.02)
                    ops.timeSeries("Path", 1, "-dt", dt, "-values", *rec, "-factor", im * 9.81)
                    ops.pattern("UniformExcitation", 1, 1, "-accel", 1)
                    alpha_m = 0.2
                    ops.rayleigh(alpha_m, 0.0, 0.0, 0.0)

                    ops.system("UmfPack")
                    ops.numberer("Plain")
                    ops.constraints("Plain")
                    ops.test("NormDispIncr", 1.0e-8, 25)
                    ops.algorithm("Newton")
                    ops.integrator("Newmark", 0.5, 0.25)
                    ops.analysis("Transient")

                    ebal = EnergyBalanceTracker(
                        ops,
                        filepath=os.path.join(run_dir, "run.ebal"),
                        ground_accel_fn=lambda t: ops.getLoadFactor(1),
                        ground_accel_dof=1,
                        rayleigh_alpha_m=alpha_m,
                    )
                    obs = EdpObserver(
                        ops,
                        run_dir=run_dir,
                        t_end=dur,
                        stories=[StoryDriftDef("S1", bot_node=1, top_node=2, height=3.0, dof=1)],
                        pfa_nodes=[2],
                        pfa_dof=1,
                        ground_accel_fn=lambda t: ops.getLoadFactor(1),
                        base_nodes=[1],
                        base_dof=1,
                        flush_every=25,
                    )
                    cfg = AdaptiveConfig(
                        desired_iter=6,
                        max_iter=25,
                        primary_algorithm=AlgorithmSpec("Newton"),
                        fallback_algorithms=default_algorithm_fallbacks(),
                        verbose=False,
                    )
                    solver = AdaptiveTransient(
                        ops,
                        total_duration=dur,
                        initial_dt=dt,
                        integrator_spec=("Newmark", 0.5, 0.25),
                        config=cfg,
                    )
                    solver.add_hook(on_after=ebal)
                    solver.add_hook(on_after=obs)
                    res = solver.run()
                    obs.flush(force=True)
                    ebal.close()

                    self.assertTrue(res.converged)
                    # Check energy conservation on the first elastic-ish run
                    if rid == 0 and li == 0:
                        eb_reader = EnergyBalanceData(os.path.join(run_dir, "run.ebal"))
                        eb_reader.load()
                        self.assertGreater(eb_reader.rows(), 50)
                        self.assertLess(eb_reader.max_abs_error_percent(), 2.0)

            manifest.save()

            # Aggregate suite with integrated ASDEA STKOEdpMonitor aggregator
            summary = aggregate_suite(suite_dir, edp="IDR", collapse_drift=0.05)
            self.assertEqual(summary["method"], "ida")
            self.assertEqual(summary["n_runs"], 6)
            self.assertEqual(len(summary["levels"]), 3)
            self.assertEqual(len(summary["curves"]), 2)
            txt = format_suite_summary(summary)
            self.assertIn("NLTH Suite Summary", txt)

            # Verify headless matplotlib export
            png_path = os.path.join(suite_dir, "ida.png")
            plot_suite_summary(summary, png_path)
            self.assertTrue(os.path.isfile(png_path) and os.path.getsize(png_path) > 1000)


class TestUpstreamEdpMonitorSelfTests(unittest.TestCase):
    def test_nlth_edp_aggregate_selftest(self):
        self.assertEqual(nlth_edp_aggregate._selftest(), 0)

    def test_edp_realtime_selftest(self):
        self.assertEqual(edp_realtime._selftest(), 0)


class TestMPCORecorderAndReader(unittest.TestCase):
    def test_mpco_config_validation(self):
        # Unicode path rejected
        cfg_bad = MPCORecorderConfig(filepath="C:/temp/čvor.mpco")
        with self.assertRaises(ValueError):
            cfg_bad.build_args()

        # ASDEA-only nodal keyword rejected in strict standard mode
        cfg_asdea = MPCORecorderConfig(filepath="out.mpco", nodal_results=("bondSlip",))
        with self.assertRaises(ValueError):
            cfg_asdea.build_args()

        # Parallel MPI naming + -sync
        cfg_mpi = MPCORecorderConfig(
            filepath="results/model.mpco",
            nodal_results=("displacement", "reactionForce"),
            element_results=("localForce",),
            dt=0.02,
            regions=(1,),
            sync=True,
        )
        resolved, args = cfg_mpi.build_args(pid=3, np=8)
        self.assertEqual(resolved, "results/model.part-3.mpco")
        self.assertEqual(
            args,
            [
                "mpco", "results/model.part-3.mpco",
                "-N", "displacement", "reactionForce",
                "-T", "dt", 0.02,
                "-E", "localForce",
                "-R", 1,
                "-sync",
            ],
        )

    def test_mpco_live_write_and_h5py_read(self):
        try:
            import h5py  # noqa: F401
            import numpy as np  # noqa: F401
        except ImportError:
            self.skipTest("h5py/numpy not installed in this Python environment")

        _build_sdof(k=1000.0, m=10.0)
        ops.timeSeries("Linear", 1)
        ops.pattern("Plain", 1, 1)
        ops.load(2, 100.0)

        with tempfile.TemporaryDirectory() as tmp:
            rec_tag, path = add_mpco_recorder(
                ops,
                MPCORecorderConfig(
                    filepath=os.path.join(tmp, "sdof_test.mpco"),
                    nodal_results=("displacement", "reactionForce"),
                    element_results=("force",),
                    sync=False,
                ),
            )
            ops.system("UmfPack")
            ops.numberer("Plain")
            ops.constraints("Plain")
            ops.test("NormDispIncr", 1.0e-10, 20)
            ops.algorithm("Newton")
            ops.integrator("LoadControl", 0.25)
            ops.analysis("Static")
            for _ in range(4):
                self.assertEqual(ops.analyze(1), 0)
            ops.wipe()  # flushes & closes HDF5 file

            if not os.path.isfile(path):
                self.skipTest("Local openseespy wheel does not bundle libhdf5 for MPCORecorder")

            with MPCOReader(path) as reader:
                self.assertEqual(reader.stages(), [1])
                self.assertIn("DISPLACEMENT", reader.nodal_results())
                ids, coords = reader.nodes()
                self.assertEqual(list(ids), [1, 2])
                times, u2 = reader.get_nodal_history("displacement", 2, component=0)
                self.assertGreaterEqual(len(times), 4)
                self.assertAlmostEqual(float(u2[-1]), 0.10, places=6)

    def test_mpco_multipart_boundary_merge(self):
        try:
            import h5py
            import numpy as np
        except ImportError:
            self.skipTest("h5py/numpy not installed")

        with tempfile.TemporaryDirectory() as tmp:
            # Create two synthetic partition files sharing boundary node 2
            for pid, node_ids, disp_vals, react_vals in [
                (0, [1, 2], [[0.0], [0.05]], [[-40.0], [-10.0]]),
                (1, [2, 3], [[0.05], [0.10]], [[-15.0], [0.0]]),
            ]:
                p = os.path.join(tmp, f"mesh.part-{pid}.mpco")
                with h5py.File(p, "w") as f:
                    sg = f.create_group("MODEL_STAGE[1]")
                    ng = sg.create_group("MODEL/NODES")
                    ng.create_dataset("ID", data=np.array(node_ids, dtype=np.int64))
                    ng.create_dataset("COORDINATES", data=np.zeros((len(node_ids), 2)))

                    for rname, vals in [("DISPLACEMENT", disp_vals), ("REACTION_FORCE", react_vals)]:
                        rg = sg.create_group(f"RESULTS/ON_NODES/{rname}")
                        rg.create_dataset("ID", data=np.array(node_ids, dtype=np.int64).reshape(-1, 1))
                        dg = rg.create_group("DATA")
                        ds = dg.create_dataset("STEP_1", data=np.array(vals, dtype=np.float64))
                        ds.attrs["STEP"] = 1
                        ds.attrs["TIME"] = 0.5

            with MPCOReader(os.path.join(tmp, "mesh.mpco")) as reader:
                self.assertEqual(len(reader.files), 2)
                ids, _ = reader.nodes()
                self.assertEqual(list(ids), [1, 2, 3])
                # Boundary node 2 displacement -> AVG (0.05 + 0.05)/2 = 0.05
                t, u = reader.get_nodal_history("displacement", [1, 2, 3], component=0)
                self.assertAlmostEqual(float(t[0]), 0.5, places=8)
                self.assertAlmostEqual(float(u[0, 0]), 0.0, places=8)
                self.assertAlmostEqual(float(u[0, 1]), 0.05, places=8)
                self.assertAlmostEqual(float(u[0, 2]), 0.10, places=8)
                # Boundary node 2 reaction -> SUM (-10 + -15) = -25
                _, r = reader.get_nodal_history("reactionForce", [1, 2, 3], component=0)
                self.assertAlmostEqual(float(r[0, 0]), -40.0, places=8)
                self.assertAlmostEqual(float(r[0, 1]), -25.0, places=8)
                self.assertAlmostEqual(float(r[0, 2]), 0.0, places=8)

    def test_level1_mmap_hyperslab_parallel_elements_drifts_and_energy(self):
        try:
            import h5py
            import numpy as np
        except ImportError:
            self.skipTest("h5py/numpy not installed")

        # Build a 2-partition, 3-story synthetic MPCO with 40 steps:
        # nodes 1 (base), 2 (story 1), 3 (story 2, shared MPI boundary), 4 (roof)
        # elements 10 (in part-0), 20 (in part-1) with cyclic force & deformation
        n_steps = 40
        times_ref = np.linspace(0.0, 3.9, n_steps)
        # Sinusoidal displacement profile u(z, t) = scale * sin(2*pi*t/2.0)
        u_s = np.sin(np.pi * times_ref)
        # Exact analytical bilinear-like loop: F = 100*u + 20*cos(pi*t) ->
        # integral of F du over one period T=2.0: int 20*cos(pi*t) * pi*cos(pi*t) dt = 20*pi
        f_e10 = 100.0 * u_s + 20.0 * np.cos(np.pi * times_ref)
        f_e20 = 50.0 * u_s + 10.0 * np.cos(np.pi * times_ref)

        with tempfile.TemporaryDirectory() as tmp:
            # Partition 0: nodes [1, 2, 3] + extra dummy nodes 100..149; element 10
            # Partition 1: nodes [3, 4] + extra dummy nodes 200..249; element 20
            p0_nodes = [1, 2, 3] + list(range(100, 150))
            p1_nodes = [3, 4] + list(range(200, 250))

            for pid, nids, eids, eforce, edisp, compressed in [
                (0, p0_nodes, [10], f_e10, u_s, False),
                (1, p1_nodes, [20], f_e20, 0.5 * u_s, True),  # mix contiguous + compressed!
            ]:
                p = os.path.join(tmp, f"frame.part-{pid}.mpco")
                with h5py.File(p, "w") as f:
                    sg = f.create_group("MODEL_STAGE[1]")
                    ng = sg.create_group("MODEL/NODES")
                    ng.create_dataset("ID", data=np.array(nids, dtype=np.int32))
                    ng.create_dataset("COORDINATES", data=np.zeros((len(nids), 3), dtype=np.float64))

                    dg_disp = sg.create_group("RESULTS/ON_NODES/DISPLACEMENT")
                    dg_disp.create_dataset("ID", data=np.array(nids, dtype=np.int32).reshape(-1, 1))
                    ddata = dg_disp.create_group("DATA")

                    dg_rf = sg.create_group("RESULTS/ON_NODES/REACTION_FORCE")
                    dg_rf.create_dataset("ID", data=np.array(nids, dtype=np.int32).reshape(-1, 1))
                    rdata = dg_rf.create_group("DATA")

                    # Element results: force & deformation
                    ef_grp = sg.create_group("RESULTS/ON_ELEMENTS/force/200-zeroLength[0:0]")
                    ef_grp.attrs["NUM_COLUMNS"] = 2
                    ef_meta = ef_grp.create_group("META")
                    ef_meta.create_dataset("COMPONENTS", data="Fx,Fy")
                    ef_grp.create_dataset("ID", data=np.array(eids, dtype=np.int32).reshape(-1, 1))
                    ef_data = ef_grp.create_group("DATA")

                    ed_grp = sg.create_group("RESULTS/ON_ELEMENTS/deformation/200-zeroLength[0:0]")
                    ed_grp.attrs["NUM_COLUMNS"] = 2
                    ed_meta = ed_grp.create_group("META")
                    ed_meta.create_dataset("COMPONENTS", data="dx,dy")
                    ed_grp.create_dataset("ID", data=np.array(eids, dtype=np.int32).reshape(-1, 1))
                    ed_data = ed_grp.create_group("DATA")

                    kw = {"compression": "gzip"} if compressed else {}
                    for si, t in enumerate(times_ref):
                        u_arr = np.zeros((len(nids), 3), dtype=np.float64)
                        r_arr = np.zeros((len(nids), 3), dtype=np.float64)
                        for idx_n, nid in enumerate(nids):
                            if nid == 1:
                                u_arr[idx_n, 0] = 0.0
                                r_arr[idx_n, 0] = -100.0 * u_s[si]
                            elif nid == 2:
                                u_arr[idx_n, 0] = 0.03 * u_s[si]
                            elif nid == 3:
                                u_arr[idx_n, 0] = 0.09 * u_s[si]  # shared boundary node
                                r_arr[idx_n, 0] = -5.0 * u_s[si]  # summed across p0 & p1
                            elif nid == 4:
                                u_arr[idx_n, 0] = 0.18 * u_s[si]

                        ds_u = ddata.create_dataset(f"STEP_{si}", data=u_arr, **kw)
                        ds_u.attrs["STEP"] = si
                        ds_u.attrs["TIME"] = t

                        ds_r = rdata.create_dataset(f"STEP_{si}", data=r_arr, **kw)
                        ds_r.attrs["STEP"] = si
                        ds_r.attrs["TIME"] = t

                        ds_ef = ef_data.create_dataset(
                            f"STEP_{si}",
                            data=np.array([[eforce[si], 0.0]], dtype=np.float64),
                            **kw,
                        )
                        ds_ef.attrs["STEP"] = si
                        ds_ef.attrs["TIME"] = t

                        ds_ed = ed_data.create_dataset(
                            f"STEP_{si}",
                            data=np.array([[edisp[si], 0.0]], dtype=np.float64),
                            **kw,
                        )
                        ds_ed.attrs["STEP"] = si
                        ds_ed.attrs["TIME"] = t

            mpco_base = os.path.join(tmp, "frame.mpco")
            with MPCOReader(mpco_base, use_mmap=True) as r_mmap, MPCOReader(mpco_base, use_mmap=False) as r_h5:
                # 1. Exact equivalence: mmap vs HDF5 hyperslab, unsorted & duplicate tags
                tags_unsorted = [4, 1, 3, 2, 3]
                t1, u1 = r_mmap.get_nodal_history("displacement", tags_unsorted, component=0)
                t2, u2 = r_h5.get_nodal_history("displacement", tags_unsorted, component=0)
                np.testing.assert_allclose(t1, times_ref, atol=1e-12)
                np.testing.assert_allclose(u1, u2, atol=1e-14)
                np.testing.assert_allclose(u1[:, 2], 0.09 * u_s, atol=1e-12)
                np.testing.assert_allclose(u1[:, 2], u1[:, 4], atol=1e-14)

                # 2. Time window + stride decimation
                t_win, u_win = r_mmap.get_nodal_history(
                    "displacement", [2, 4], component=0, t_min=0.5, t_max=2.5, stride=2
                )
                self.assertTrue(np.all(t_win >= 0.5) and np.all(t_win <= 2.5))
                self.assertGreater(len(t_win), 5)

                # 3. Parallel workers=2 matches workers=1 for both AVG & SUM
                t_par, u_par = r_mmap.get_nodal_history("displacement", [1, 2, 3, 4], component=0, workers=2)
                t_seq, u_seq = r_mmap.get_nodal_history("displacement", [1, 2, 3, 4], component=0, workers=1)
                np.testing.assert_allclose(t_par, t_seq, atol=1e-14)
                np.testing.assert_allclose(u_par, u_seq, atol=1e-14)

                _, rf_par = r_mmap.get_nodal_history("reactionForce", [1, 3], component=0, workers=2)
                np.testing.assert_allclose(rf_par[:, 1], -10.0 * u_s, atol=1e-12)  # -5 + -5

                # 4. Element headers & element history across partitions
                headers = r_mmap.element_headers("force")
                self.assertIn("200-zeroLength[0:0]", headers)
                self.assertEqual(headers["200-zeroLength[0:0]"]["element_ids"], [10, 20])
                te, fe = r_mmap.get_element_history("force", [10, 20], component=0, workers=2)
                _, de = r_mmap.get_element_history("deformation", [10, 20], component=0)
                np.testing.assert_allclose(te, times_ref, atol=1e-12)
                np.testing.assert_allclose(fe[:, 0], f_e10, atol=1e-12)
                np.testing.assert_allclose(fe[:, 1], f_e20, atol=1e-12)

                # 5. Vectorized inter-story drift
                stories = [
                    StoryDriftDef("S1", bot_node=1, top_node=2, height=3.0, dof=1),  # max 0.01
                    StoryDriftDef("S2", bot_node=2, top_node=3, height=3.0, dof=1),  # max 0.02
                    StoryDriftDef("S3", bot_node=3, top_node=4, height=3.0, dof=1),  # max 0.03
                ]
                dr = compute_interstory_drift(r_mmap, stories)
                self.assertEqual(dr.critical_story, "S3")
                self.assertAlmostEqual(dr.max_drift, 0.03 * float(np.max(np.abs(u_s))), places=6)
                self.assertAlmostEqual(float(dr.peak_abs_drift[0]), 0.01 * float(np.max(np.abs(u_s))), places=6)

                # 6. Vectorized hysteretic energy (2 elements simultaneously + 3D multi-DOF check)
                eh = compute_hysteretic_energy(fe, de, times=te)
                self.assertEqual(eh.cumulative.shape, (n_steps, 2))
                self.assertAlmostEqual(float(eh.cumulative[0, 0]), 0.0, places=12)
                self.assertGreater(float(eh.total[0]), 0.0)
                # Element 20 has 0.5x force and 0.5x disp -> 0.25x energy of element 10
                self.assertAlmostEqual(float(eh.total[1]) / float(eh.total[0]), 0.25, places=6)

                # 7. Envelopes with NaN audit & base shear
                noisy = u_seq[:, 1].copy()
                noisy[5] = np.nan
                env = compute_envelopes(noisy, times=t_seq)
                self.assertEqual(env.nonfinite_count, 1)
                self.assertTrue(math.isfinite(float(env.abs_max)))

                _, vbase = compute_base_shear(r_mmap, base_nodes=[1], component=0)
                np.testing.assert_allclose(vbase, 100.0 * u_s, atol=1e-12)

    def test_level2_parquet_etl_and_polars_rust_analytics(self):
        try:
            import h5py
            import numpy as np
            import polars as pl
            from polars.testing import assert_frame_equal
        except ImportError:
            self.skipTest("h5py/numpy/polars not installed")

        # Create a 6-run IDA suite (2 records x 3 IM levels) with .mpco files
        n_steps = 30
        times_ref = np.linspace(0.0, 2.9, n_steps)
        stories = [
            StoryDriftDef("S1", bot_node=1, top_node=2, height=3.0, dof=1),
            StoryDriftDef("S2", bot_node=2, top_node=3, height=3.0, dof=1),
        ]

        with tempfile.TemporaryDirectory() as tmp:
            suite_dir = os.path.join(tmp, "ida_suite")
            parquet_dir = os.path.join(tmp, "parquet_out")
            os.makedirs(suite_dir, exist_ok=True)
            manifest = SuiteManifest(suite_dir, method="ida")

            for rid_str, phase in [("001", 0.0), ("002", 0.4)]:
                for li, im in enumerate((0.2, 0.5, 1.0)):
                    subdir = f"rec_{rid_str}_L{li}"
                    rdir = os.path.join(suite_dir, subdir)
                    os.makedirs(rdir, exist_ok=True)
                    manifest.add_run(subdir, im=im, record_id=rid_str, level_index=li, set_name="gm")

                    wave = np.sin(2.0 * np.pi * times_ref / 1.5 + phase)
                    u1 = np.zeros(n_steps)
                    u2 = (0.015 * im) * wave
                    u3 = (0.045 * im) * wave
                    force_el = 200.0 * u2 + (15.0 * im) * np.cos(2.0 * np.pi * times_ref / 1.5 + phase)

                    p = os.path.join(rdir, "model.mpco")
                    with h5py.File(p, "w") as f:
                        sg = f.create_group("MODEL_STAGE[1]")
                        ng = sg.create_group("MODEL/NODES")
                        ng.create_dataset("ID", data=np.array([1, 2, 3], dtype=np.int32))
                        ng.create_dataset("COORDINATES", data=np.zeros((3, 3), dtype=np.float64))

                        dg = sg.create_group("RESULTS/ON_NODES/DISPLACEMENT")
                        dg.create_dataset("ID", data=np.array([1, 2, 3], dtype=np.int32).reshape(-1, 1))
                        dd = dg.create_group("DATA")

                        rg = sg.create_group("RESULTS/ON_NODES/REACTION_FORCE")
                        rg.create_dataset("ID", data=np.array([1, 2, 3], dtype=np.int32).reshape(-1, 1))
                        rd = rg.create_group("DATA")

                        ef = sg.create_group("RESULTS/ON_ELEMENTS/force/200-zeroLength[0:0]")
                        ef.attrs["NUM_COLUMNS"] = 1
                        ef.create_dataset("ID", data=np.array([10], dtype=np.int32).reshape(-1, 1))
                        efd = ef.create_group("DATA")

                        ed = sg.create_group("RESULTS/ON_ELEMENTS/deformation/200-zeroLength[0:0]")
                        ed.attrs["NUM_COLUMNS"] = 1
                        ed.create_dataset("ID", data=np.array([10], dtype=np.int32).reshape(-1, 1))
                        edd = ed.create_group("DATA")

                        for si, t in enumerate(times_ref):
                            ds_u = dd.create_dataset(
                                f"STEP_{si}",
                                data=np.array([[u1[si], 0.0], [u2[si], 0.0], [u3[si], 0.0]], dtype=np.float64),
                            )
                            ds_u.attrs["STEP"] = si
                            ds_u.attrs["TIME"] = t

                            ds_r = rd.create_dataset(
                                f"STEP_{si}",
                                data=np.array([[-force_el[si], 0.0], [0.0, 0.0], [0.0, 0.0]], dtype=np.float64),
                            )
                            ds_r.attrs["STEP"] = si
                            ds_r.attrs["TIME"] = t

                            ds_f = efd.create_dataset(f"STEP_{si}", data=np.array([[force_el[si]]], dtype=np.float64))
                            ds_f.attrs["STEP"] = si
                            ds_f.attrs["TIME"] = t

                            ds_d = edd.create_dataset(f"STEP_{si}", data=np.array([[u2[si]]], dtype=np.float64))
                            ds_d.attrs["STEP"] = si
                            ds_d.attrs["TIME"] = t

            manifest.save()

            # 1. Discover & export entire suite in parallel to ZSTD Parquet
            runs = discover_suite_runs(suite_dir, mpco_filename="model.mpco")
            self.assertEqual(len(runs), 6)
            spec = MPCOExportSpec(
                nodal_results=("displacement", "reactionForce"),
                node_tags=[1, 2, 3],
                element_results=("force", "deformation"),
                element_tags=[10],
                stories=stories,
                base_nodes=[1],
                float_dtype="float64",
            )
            suite_meta = export_suite_to_parquet(runs, parquet_dir, spec, workers=2)
            self.assertEqual(suite_meta["n_runs"], 6)
            self.assertIn("nodal_DISPLACEMENT", suite_meta["tables"])
            self.assertIn("drifts", suite_meta["tables"])
            self.assertIn("base_shear", suite_meta["tables"])

            # 2. Verify Polars (Rust) lazy analytics match Level-1 NumPy to machine precision
            ana = MPCOParquetAnalytics(parquet_dir)
            self.assertIn("elem_force", ana.tables())

            # Compare precomputed drifts vs on-the-fly Polars drifts from nodal_DISPLACEMENT
            drifts_pre = ana.drifts(streaming=True).sort(["record_id", "story", "step"])
            drifts_dyn = ana.drifts(stories=stories, streaming=True).sort(["record_id", "story", "step"])
            np.testing.assert_allclose(
                drifts_pre["drift"].to_numpy(),
                drifts_dyn["drift"].to_numpy(),
                atol=1e-14,
            )

            # Compare eager vs streaming execution via polars.testing.assert_frame_equal
            env_stream = ana.drift_envelopes(streaming=True).sort(["record_id", "story"])
            env_eager = ana.drift_envelopes(streaming=False).sort(["record_id", "story"])
            assert_frame_equal(env_stream, env_eager)

            # Verify hysteretic energy in Polars matches Level-1 NumPy compute_hysteretic_energy
            eh_pl = ana.hysteretic_energy(summary_only=True, streaming=True)
            row_001_L2 = eh_pl.filter(pl.col("record_id") == "rec_001_L2")
            self.assertEqual(row_001_L2.height, 1)
            with MPCOReader(os.path.join(suite_dir, "rec_001_L2", "model.mpco")) as r_chk:
                _, f_chk = r_chk.get_element_history("force", 10, component=0)
                _, d_chk = r_chk.get_element_history("deformation", 10, component=0)
                eh_np = compute_hysteretic_energy(f_chk, d_chk)
            self.assertAlmostEqual(
                float(row_001_L2["hysteretic_energy_residual"][0]),
                float(eh_np.total),
                places=10,
            )

            # Verify IDA per-IM statistical summary (median, p16, p84, collapse probability)
            max_idr_per_run = (
                env_stream.group_by(["record_id", "im"])
                .agg(pl.col("drift_abs_max").max().alias("max_idr"))
            )
            ida = ana.ida_summary(max_idr_per_run, edp_col="max_idr", collapse_limit=0.008)
            self.assertEqual(ida.height, 3)  # 3 IM levels: 0.2, 0.5, 1.0
            self.assertEqual(ida["n_records"].to_list(), [2, 2, 2])
            self.assertAlmostEqual(float(ida["p_collapse"][0]), 0.0, places=6)   # IM=0.2 -> max_idr ~0.002
            self.assertAlmostEqual(float(ida["p_collapse"][2]), 1.0, places=6)   # IM=1.0 -> max_idr ~0.010 >= 0.008

            # 3. Verify CLI stko-mpco-export end-to-end (--input & --suite-dir + --float32)
            cli_out = os.path.join(tmp, "cli_single")
            rc = cli_export([
                "--input", os.path.join(suite_dir, "rec_001_L0", "model.mpco"),
                "--out", cli_out,
                "--nodes", "1-3",
                "--nodal", "displacement",
                "--float32",
                "--record-id", "001",
                "--im", "0.2",
            ])
            self.assertEqual(rc, 0)
            df_cli = pl.read_parquet(os.path.join(cli_out, "nodal_DISPLACEMENT.parquet"))
            self.assertEqual(df_cli.schema["record_id"], pl.String)
            self.assertEqual(df_cli["record_id"][0], "001")  # leading zeros preserved!
            self.assertEqual(df_cli.schema["c0"], pl.Float32)

    def test_level3_rust_mpco_fast_differential_and_streaming_envelopes(self):
        if not HAS_RUST_BACKEND:
            self.skipTest("Level-3 Rust backend 'mpco_fast' is not installed")
        import h5py
        import numpy as np

        info = mpco_fast_info()
        self.assertTrue(info["available"])
        self.assertGreaterEqual(info["rayon_threads"], 1)

        # Build 3-partition contiguous uncompressed MPCO with shared boundary nodes 2 & 3
        n_steps = 60
        times_ref = np.linspace(0.0, 5.9, n_steps)
        rng = np.random.default_rng(123)

        with tempfile.TemporaryDirectory() as tmp:
            p_nodes = [
                [1, 2, 10, 11],
                [2, 3, 20, 21],
                [3, 4, 30, 31],
            ]
            p_elems = [[101, 102], [201], [301, 302]]
            disp_truth = rng.standard_normal((n_steps, 40, 3))
            react_part = [rng.standard_normal((n_steps, len(ns), 3)) for ns in p_nodes]
            eforce_part = [rng.standard_normal((n_steps, len(es), 6)) for es in p_elems]
            edef_part = [rng.standard_normal((n_steps, len(es), 6)) for es in p_elems]

            for pid in range(3):
                p = os.path.join(tmp, f"rust_test.part-{pid}.mpco")
                nids = p_nodes[pid]
                eids = p_elems[pid]
                with h5py.File(p, "w") as f:
                    sg = f.create_group("MODEL_STAGE[1]")
                    ng = sg.create_group("MODEL/NODES")
                    ng.create_dataset("ID", data=np.array(nids, dtype=np.int32))
                    ng.create_dataset("COORDINATES", data=np.zeros((len(nids), 3)))

                    dg = sg.create_group("RESULTS/ON_NODES/DISPLACEMENT")
                    dg.create_dataset("ID", data=np.array(nids, dtype=np.int32).reshape(-1, 1))
                    ddata = dg.create_group("DATA")

                    rg = sg.create_group("RESULTS/ON_NODES/REACTION_FORCE")
                    rg.create_dataset("ID", data=np.array(nids, dtype=np.int32).reshape(-1, 1))
                    rdata = rg.create_group("DATA")

                    ef = sg.create_group("RESULTS/ON_ELEMENTS/force/200-beam[0:0]")
                    ef.attrs["NUM_COLUMNS"] = 6
                    ef.create_dataset("ID", data=np.array(eids, dtype=np.int32).reshape(-1, 1))
                    efdata = ef.create_group("DATA")

                    ed = sg.create_group("RESULTS/ON_ELEMENTS/deformation/200-beam[0:0]")
                    ed.attrs["NUM_COLUMNS"] = 6
                    ed.create_dataset("ID", data=np.array(eids, dtype=np.int32).reshape(-1, 1))
                    eddata = ed.create_group("DATA")

                    for si, t in enumerate(times_ref):
                        d_arr = np.stack([disp_truth[si, nid] for nid in nids], axis=0)
                        ds = ddata.create_dataset(f"STEP_{si}", data=d_arr)
                        ds.attrs["STEP"] = si
                        ds.attrs["TIME"] = t

                        rs = rdata.create_dataset(f"STEP_{si}", data=react_part[pid][si])
                        rs.attrs["STEP"] = si
                        rs.attrs["TIME"] = t

                        fs = efdata.create_dataset(f"STEP_{si}", data=eforce_part[pid][si])
                        fs.attrs["STEP"] = si
                        fs.attrs["TIME"] = t

                        eds = eddata.create_dataset(f"STEP_{si}", data=edef_part[pid][si])
                        eds.attrs["STEP"] = si
                        eds.attrs["TIME"] = t

            base = os.path.join(tmp, "rust_test.mpco")
            with MPCOReader(base, backend="rust") as r_rs, MPCOReader(base, backend="python") as r_py:
                # 1. Nodal displacement (AVG) & reactionForce (SUM) unsorted + duplicates
                q_nodes = [4, 2, 3, 1, 20, 2, 31]
                t_rs, u_rs = r_rs.get_nodal_history("displacement", q_nodes)
                t_py, u_py = r_py.get_nodal_history("displacement", q_nodes)
                np.testing.assert_allclose(t_rs, t_py, atol=1e-14)
                np.testing.assert_allclose(u_rs, u_py, atol=1e-13)

                _, rf_rs = r_rs.get_nodal_history("reactionForce", q_nodes, t_min=1.0, t_max=4.5, stride=2)
                _, rf_py = r_py.get_nodal_history("reactionForce", q_nodes, t_min=1.0, t_max=4.5, stride=2)
                np.testing.assert_allclose(rf_rs, rf_py, atol=1e-13)

                # 2. Element history across 3 partitions
                q_elems = [302, 101, 201, 102, 301]
                te_rs, f_rs = r_rs.get_element_history("force", q_elems)
                te_py, f_py = r_py.get_element_history("force", q_elems)
                np.testing.assert_allclose(te_rs, te_py, atol=1e-14)
                np.testing.assert_allclose(f_rs, f_py, atol=1e-13)

                # 3. Streaming low-RAM envelopes: Rust vs Python exact match
                _, env_rs = r_rs.get_nodal_envelopes("displacement", q_nodes)
                _, env_py = r_py.get_nodal_envelopes("displacement", q_nodes)
                np.testing.assert_allclose(env_rs.max, env_py.max, atol=1e-13)
                np.testing.assert_allclose(env_rs.min, env_py.min, atol=1e-13)
                np.testing.assert_allclose(env_rs.abs_max, env_py.abs_max, atol=1e-13)
                np.testing.assert_allclose(env_rs.residual, env_py.residual, atol=1e-13)
                np.testing.assert_array_equal(env_rs.idx_at_abs_max, env_py.idx_at_abs_max)
                np.testing.assert_allclose(env_rs.t_at_abs_max, env_py.t_at_abs_max, atol=1e-14)
                self.assertEqual(env_rs.nonfinite_count, env_py.nonfinite_count)

                # 4. Rust inter-story drift vs Python inter-story drift
                stories = [
                    StoryDriftDef("S1", bot_node=1, top_node=2, height=3.5, dof=1),
                    StoryDriftDef("S2", bot_node=2, top_node=3, height=3.2, dof=2),
                    StoryDriftDef("S3", bot_node=3, top_node=4, height=3.0, dof=1),
                ]
                dr_rs = compute_interstory_drift(r_rs, stories)
                dr_py = compute_interstory_drift(r_py, stories)
                np.testing.assert_allclose(dr_rs.drifts, dr_py.drifts, atol=1e-13)
                np.testing.assert_allclose(dr_rs.peak_abs_drift, dr_py.peak_abs_drift, atol=1e-13)
                np.testing.assert_allclose(dr_rs.residual_drift, dr_py.residual_drift, atol=1e-13)
                self.assertEqual(dr_rs.critical_story, dr_py.critical_story)

                # 5. Rust hysteretic energy vs Python across 1D, 2D, and 3D multi-DOF shapes
                _, d_rs = r_rs.get_element_history("deformation", q_elems)
                for f_in, u_in in [
                    (f_rs[:, 0, 0], d_rs[:, 0, 0]),          # 1D
                    (f_rs[:, :, 0], d_rs[:, :, 0]),          # 2D
                    (f_rs, d_rs),                            # 3D multi-DOF
                ]:
                    eh_rs = compute_hysteretic_energy(f_in, u_in, use_rust=True)
                    eh_py = compute_hysteretic_energy(f_in, u_in, use_rust=False)
                    np.testing.assert_allclose(eh_rs.cumulative, eh_py.cumulative, atol=1e-11)
                    np.testing.assert_allclose(eh_rs.total, eh_py.total, atol=1e-11)
                    np.testing.assert_allclose(eh_rs.peak, eh_py.peak, atol=1e-11)
                    self.assertEqual(eh_rs.nonfinite_count, eh_py.nonfinite_count)


class TestSafeModelAndTypeStubs(unittest.TestCase):
    def test_safe_model_pattern_validation(self):
        m = SafeModel(ops, strict=True)
        m.wipe()
        m.model(ndm=1, ndf=1)
        m.node(1, 0.0)
        m.node(2, 0.0)
        m.fix(1, 1)
        m.uniaxialMaterial("Elastic", 1, 1000.0)
        m.element("zeroLength", 1, 1, 2, "-mat", 1, "-dir", 1)

        # Loading before any Plain pattern -> error
        with self.assertRaises(SafeModelError):
            m.load(2, 10.0)

        m.timeSeries("Linear", 1)
        m.pattern("Plain", 1, 1)
        m.load(2, 10.0, pattern=1)  # OK

        # Undefined pattern -> error
        with self.assertRaises(SafeModelError):
            m.load(2, 10.0, pattern=99)

        # Stale pattern after creating a second Plain pattern -> error
        m.pattern("Plain", 2, 1)
        with self.assertRaises(SafeModelError):
            m.load(2, 10.0, pattern=1)
        m.load(2, 10.0, pattern=2)  # OK

    def test_safe_model_chained_mp_and_eigen_guards(self):
        m = SafeModel(ops, strict=True)
        m.wipe()
        m.model(ndm=1, ndf=1)
        # Reproduces Issue #1443 problematicV1 tags (node6=4 < node5=5)
        m.node(1, 0.0, "-mass", 0.0)
        m.node(2, 0.0, "-mass", 2.0)
        m.node(3, 0.0, "-mass", 2.0)
        m.node(6, 0.0, "-mass", 4.0)
        m.node(5, 0.0, "-mass", 2.0)
        m.node(4, 0.0, "-mass", 8.0)
        m.fix(1, 1)
        m.uniaxialMaterial("Elastic", 1, 2.25e3)
        m.element("zeroLength", 1, 1, 2, "-mat", 1, "-dir", 1)
        m.equalDOF(2, 3, 1)
        m.equalDOF(2, 5, 1)
        m.equalDOF(3, 6, 1)
        m.equalDOF(5, 4, 1)  # reversed tag chain 2 -> 5 -> 4

        diag = m.diagnostics()
        self.assertEqual(len(diag["mp_chains"]), 2)
        self.assertEqual(len(diag["mp_chains_with_reversed_tags"]), 1)

        # Transformation blocked on chained MPs
        with self.assertRaises(SafeModelError):
            m.constraints("Transformation")

        # eigen() without setting constraints first blocked on chained MPs
        m.wipeAnalysis()
        with self.assertRaises(SafeModelError):
            m.eigen(1)

        # Auto + -fullGenLapack blocked (spurious lambda=1.0 bug)
        m.constraints("Auto", "-autoPenalty", 6.0)
        with self.assertRaises(SafeModelError):
            m.eigen("-fullGenLapack", 1)

        # Auto + default eigen(1) succeeds with exact T1 = 0.5620 s
        lam = m.eigen(1)
        T1 = 2.0 * math.pi / math.sqrt(lam[0])
        self.assertAlmostEqual(T1, 0.561986, places=4)

    def test_safe_model_parallel_guards(self):
        m = SafeModel(ops, strict=True, _force_np=4)
        m.wipe()
        m.model(ndm=1, ndf=1)
        m.node(1, 0.0)
        m.node(2, 0.0)
        m.fix(1, 1)

        with self.assertRaises(SafeModelError):
            m.numberer("RCM")
        with self.assertRaises(SafeModelError):
            m.system("UmfPack")
        with self.assertRaises(SafeModelError):
            m.integrator("DisplacementControl", 2, 1, 0.01)
        with self.assertRaises(SafeModelError):
            m.integrator("DistributedDisplacementControl", 2, 1, 0.01)

    def test_pep561_type_stubs_parse_cleanly(self):
        import ast

        stubs_dir = os.path.join(_REPO_PYTOOLS, "openseespy-stubs")
        for fname in ("__init__.pyi", "opensees.pyi"):
            fpath = os.path.join(stubs_dir, fname)
            self.assertTrue(os.path.isfile(fpath), f"Missing stub: {fpath}")
            with open(fpath, "r", encoding="utf-8") as fh:
                ast.parse(fh.read(), filename=fpath)


if __name__ == "__main__":
    unittest.main(verbosity=2)
