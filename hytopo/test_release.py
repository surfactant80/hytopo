"""Regression tests for template control, shooting, compact CLI and batched tracking."""

from dataclasses import replace
from pathlib import Path
import tempfile
import unittest
from types import SimpleNamespace
from unittest.mock import patch

import numpy as np

from .cage import Cage
from .cli import build_parser, make_config
from .committor import estimate, passage, shot_mdp, inspect_source
from .initial_state import SiteFlux, check_template, resolve_selections
from .trajectory import create_context
from .tracking import TrackingParameters, build_cage_events


class ShootingTests(unittest.TestCase):
    def test_crosscheck_not_just_atom_count(self):
        import MDAnalysis as mda

        u = mda.Universe.empty(3, atom_resindex=[0, 0, 0], trajectory=True)
        u.add_TopologyAttr("names", ["OW", "HW1", "HW2"])
        u.add_TopologyAttr("resnames", ["SOL"])
        u.atoms.positions = [[0, 0, 0], [0.9, 0, 0], [0, 0.9, 0]]
        u.dimensions = np.array([20, 20, 20, 90, 90, 90])
        base = {"dt": ".001", "ref-t": "260", "tcoupl": "V-rescale"}
        tpr = "dt = 0.001\nref-t: 260\ntcoupl = V-rescale\nSETTLE, doh= .09, dhh= .12728"
        with tempfile.TemporaryDirectory() as d:
            prefix = Path(d) / "npt"
            self.assertFalse(inspect_source(u, prefix, base, tpr)["errors"])
            prefix.with_suffix(".log").write_text("ref-t: 250\ndt = .002")
            result = inspect_source(
                u, prefix, base, tpr.replace("doh= .09", "doh= .09572")
            )
            self.assertEqual(result["status"], "blocked")
            self.assertEqual(len(result["errors"]), 3)

    def test_classification(self):
        self.assertEqual(estimate(20, 20, 0)["classification"], "inconclusive")
        self.assertEqual(estimate(60, 60, 0)["classification"], "near_half")
        self.assertEqual(estimate(60, 60, 1)["classification"], "unresolved")
        self.assertEqual(estimate(3, 2, 5)["observed_bounds"], [0.2, 0.7])
        self.assertIsNone(estimate(0, 0, 12)["q_B_decided"])
        self.assertEqual(estimate(12, 0, 0)["classification"], "below_half")
        self.assertEqual(estimate(0, 12, 0)["classification"], "above_half")

    def test_first_passage_resets_on_recrossing(self):
        self.assertEqual(
            passage(enumerate([8, 8, 1, 0, 0, 0, 8, 8, 8]), 0, 8, 2), ("A", 3, 5)
        )
        self.assertEqual(
            passage(enumerate([0, 1, 8, 9, 10, 1, 0]), 0, 8, 2), ("B", 2, 4)
        )
        self.assertEqual(passage(enumerate([0, 0, 8, 8]), 0, 8, 2)[0], "unresolved")
        with self.assertRaises(ValueError):
            passage([(2, 1), (2, 0)], 0, 8, 1)

    def test_independent_randomization(self):
        base = {
            "ref-t": "260",
            "gen-temp": "200",
            "dt": "0.001",
            "tcoupl": "V-rescale",
            "pcoupl": "Parrinello-Rahman",
        }
        for seed in [173, 175]:
            text = shot_mdp(base, 5000, 20, seed)
            self.assertIn("gen-temp = 260.0", text)
            self.assertIn(f"gen-seed = {seed}", text)
            self.assertIn(f"ld-seed = {seed+1}", text)
            self.assertIn("nsteps = 5000000", text)
            self.assertIn("pcoupl = Parrinello-Rahman", text)
        self.assertEqual(base["gen-temp"], "200")
        with self.assertRaises(ValueError):
            shot_mdp(dict(base, pull="yes"), 100, 10, 1)


class WorkflowTests(unittest.TestCase):
    def test_crystal_and_overrides(self):
        with tempfile.TemporaryDirectory() as out:
            top = Path(__file__).parent / "ideal_crystal" / "sII.pdb"
            cfg = resolve_selections(
                make_config(build_parser().parse_args([str(top), "-outdir", out]))
            )
            ctx = create_context(cfg)
            self.assertFalse(check_template(cfg, ctx).nucleation.enabled)
            cfg = replace(cfg, nucleation=replace(cfg.nucleation, template="absent"))
            self.assertTrue(check_template(cfg, ctx).nucleation.enabled)
            cfg = replace(cfg, nucleation=replace(cfg.nucleation, template="present"))
            self.assertFalse(check_template(cfg, ctx).nucleation.nucleus_path)

    def test_flux(self):
        flux = SiteFlux()
        for i, kind in enumerate(("partial", "5^12", "5^12_6^2", "open_cage")):
            c = Cage(
                tuple(range(20)),
                (),
                (),
                kind,
                (0.0, 0.0, 0.0),
                0,
                i,
                2,
                1.0,
                occupant_ids=(0, 1),
            )
            r = SimpleNamespace(
                n_guest=2, cages=[c, replace(c, occupant_ids=(), guest_id=-1)]
            )
            flux.update(SimpleNamespace(frame_index=i, time_ps=i, cage_result=r))
        self.assertEqual(
            [r[2:] for r in flux.rows], [(0, 0, 0), (2, 0, 2), (0, 0, 2), (0, 2, 0)]
        )
        self.assertEqual(flux.transitions.sum(), 4)

    def test_batch_quality_equal_in_pbc(self):
        rng = np.random.default_rng(22)
        xyz = rng.uniform(0, 40, (120, 3))
        records = [
            Cage(
                tuple(range(i, i + 20 + i % 3)),
                (),
                (),
                "5^12",
                (1.0, 39.0, 1.0),
                i,
                0,
                2,
                1.0,
                occupant_ids=(i,),
            )
            for i in range(20)
        ]
        for angle in (90.0, 74.0):
            args = (
                0,
                0.0,
                records,
                None,
                xyz,
                np.array([40.0, 40.0, 40.0, 90.0, 90.0, angle]),
                TrackingParameters(),
            )
            with patch("hytopo.tracking._batch_quality", return_value={}):
                reference = build_cage_events(*args)
            self.assertEqual(reference, build_cage_events(*args))
