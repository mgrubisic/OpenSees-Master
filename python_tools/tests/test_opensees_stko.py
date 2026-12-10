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
    MPCORecorderConfig,
    MPCOReader,
    SafeModel,
    SafeModelError,
    StoryDriftDef,
    SuiteManifest,
    add_mpco_recorder,
    aggregate_suite,
    default_algorithm_fallbacks,
    format_suite_summary,
    plot_suite_summary,
)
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
