"""Physical-time, shared-face and identity controls for local nucleation."""

from dataclasses import replace
import pickle
from types import SimpleNamespace
import unittest
from unittest.mock import patch
from tempfile import TemporaryDirectory
from pathlib import Path

import numpy as np

from .cage import Cage
from .cli import build_parser, make_config
from .embryo import Component, NucleusPath, Point, components
from .nucleation import NucleationParameters


def sample(i, atoms, size=3, closed=1):
    p = Point(
        i,
        20.0 * i,
        0,
        size,
        closed,
        0,
        closed,
        0,
        0,
        len(atoms),
        0,
        0,
        1,
        0,
        1.0,
        1.0,
        1.0,
        1.0,
        False,
    )
    return Component(p, set(atoms), {1}, [])


class EmbryoTests(unittest.TestCase):
    def setUp(self):
        self.params = NucleationParameters(
            nucleus_path=True, window_ps=60.0, horizon_ps=180.0, gap_ps=20.0
        )

    def test_growth_requires_two_windows_and_forward_data(self):
        path = NucleusPath(self.params)
        for i in range(9):
            path.observe(
                i, 20 * i, [sample(i, range(32), 3 if i < 5 else 6, 1 if i < 5 else 2)]
            )
        self.assertEqual(path.decisions(), [])
        resumed = pickle.loads(pickle.dumps(path))
        resumed.observe(9, 180, [sample(9, range(32), 6, 2)])
        [(pt, initial, late, growth)] = resumed.decisions()
        self.assertEqual((pt.frame, initial, late, growth), (0, 1.0, 1.0, 3.0))
        with self.assertRaises(ValueError):
            resumed.observe(10, 180, [])

    def test_swapping_material_is_not_growth_even_at_same_position(self):
        path = NucleusPath(self.params)
        for i in range(30):
            a = 100 * i
            path.observe(i, 20 * i, [sample(i, range(a, a + 32), 3 + i, 2)])
        self.assertEqual(path.decisions(), [])
        self.assertEqual(len(path.tracks), 30)

    def test_static_and_open_only_do_not_trigger(self):
        for closed in (0, 2):
            path = NucleusPath(self.params)
            for i in range(20):
                path.observe(
                    i, 20 * i, [sample(i, range(32), 8 if closed else i + 3, closed)]
                )
            self.assertFalse(path.decisions())

    def test_gap_budget_and_split_merge(self):
        path = NucleusPath(self.params)
        for i, groups in enumerate(
            [
                [range(40)],
                [],
                [range(40)],
                [range(20), range(20, 40)],
                [range(40)],
                [],
                [],
                [range(40)],
            ]
        ):
            path.observe(i, 20 * i, [sample(i, atoms) for atoms in groups])
        self.assertEqual(path.tracks[1][1].gap_steps, 1)
        self.assertEqual({e[-1] for e in path.events}, {"split_link", "merge_link"})
        self.assertNotEqual(path.tracks[1][-1].frame, 7)

    def test_same_side_and_periodic_face(self):
        xyz = np.array([[0, 1, 0], [0, 0, 1], [0, -1, 0], [0, 0, -1]], dtype=float)

        def cage(x, face):
            return Cage(tuple(range(4)), (), (face,), "5^12", (x, 0, 0), -1, 0, 2, 1.0)

        result = SimpleNamespace(
            guest_results=[],
            cages=[cage(29.0, 1), cage(1.0, 1)],
            face_nodes={1: (0, 1, 2, 3)},
        )
        frame = SimpleNamespace(
            cage_result=result,
            frame_index=0,
            time_ps=0.0,
            oxygen_positions=xyz,
            hop_result=SimpleNamespace(labels=np.zeros(4)),
            box=np.array([30.0, 30.0, 30.0, 90.0, 90.0, 90.0]),
        )
        [group] = components(frame, 0.45)
        self.assertAlmostEqual(group.point.rg_A, 1.0)
        self.assertEqual(
            (group.point.waters, group.point.closed, group.point.empty), (4, 2, 2)
        )
        result.cages[1] = cage(28.0, 1)
        self.assertEqual(len(components(frame, 0.45)), 2)
        result.cages[1] = cage(1.0, 2)
        self.assertEqual(len(components(frame, 0.45)), 2)

    def test_cli(self):
        args = build_parser().parse_args(["-top", "test.gro", "--nucleus-only"])
        cfg = make_config(args)
        cfg.validate()
        self.assertTrue(cfg.find_cages and cfg.nucleation.nucleus_path)
        self.assertFalse(cfg.output.write_shell_table)
        with self.assertRaises(ValueError):
            replace(cfg, cage=replace(cfg.cage, search="guest")).validate()

    def test_recurring_skeleton_is_not_a_growing_embryo(self):
        path = NucleusPath(self.params)
        shell = Cage(tuple(range(20)), (), (), "5^12", (3.0, 2.0, 1.0), -1, 0, 2, 1.0)
        frame = SimpleNamespace(
            cage_result=SimpleNamespace(cages=[shell], guest_results=[], n_guest=0),
            box=np.array([30.0, 30.0, 30.0, 90.0, 90.0, 90.0]),
            hop_result=SimpleNamespace(labels=np.zeros(20)),
            oxygen_positions=np.zeros((20, 3)),
        )
        for i in range(10):
            frame.frame_index, frame.time_ps = i, 20.0 * i
            frame.cage_result.cages = [] if i == 4 else [shell]
            path.update(frame)
        self.assertFalse(path.decisions())
        frame.frame_index, frame.time_ps = 0, 0.0
        context = SimpleNamespace(
            oxygen_atoms=SimpleNamespace(indices=np.arange(20) * 4), bromide_atoms=None
        )
        summary = {}
        with TemporaryDirectory() as tmp, patch(
            "hytopo.embryo.replay", return_value=frame
        ):
            path._cores(Path(tmp), context, summary, None)
        core = summary["first_recurring_core"]
        self.assertEqual(core["framework_atoms_1based"], list(range(1, 81, 4)))
        self.assertAlmostEqual(core["window_fraction"], 8 / 9)
