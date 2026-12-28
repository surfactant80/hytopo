"""Regression cases for finite sampling, missed observations, and pathway rates."""

import csv
import json
import math
import tempfile
from pathlib import Path
from types import SimpleNamespace
import unittest

from .cage import Cage
from .lifetimes import ClosedRuns
from .network import TransitionNetwork
from .tracking import CageTracker
from .pathway_plot import pairs, draw


def cage():
    return Cage(tuple(range(20)), (), (), "5^12", (0.0, 0.0, 0.0), -1, 0, 2, 1.0)


class SamplingTests(unittest.TestCase):
    def result(self, observed, times):
        runs = ClosedRuns()
        for i, (flag, t) in enumerate(zip(observed, times)):
            runs.update(
                SimpleNamespace(
                    frame_index=i * 5,
                    time_ps=t,
                    cage_result=SimpleNamespace(cages=[cage()] if flag else []),
                )
            )
        with tempfile.TemporaryDirectory() as out:
            summary = runs.write(out)
            with (Path(out) / "closed_cage_runs.tsv").open() as source:
                rows = list(csv.DictReader(source, delimiter="\t"))
        return summary, rows

    def test_single_sample_and_irregular_grid(self):
        s, [r] = self.result([0, 1, 0], [0, 70, 200])
        self.assertEqual(float(r["conditional_upper_ps"]), 200.0)
        self.assertEqual(r["single_sample"], "1")
        self.assertIsNone(s["persistence"][0]["lag_ps"])
        self.assertIsNone(s["persistence"][0]["exponential_scale_ps"])

    def test_reclosure_and_thinning(self):
        s, rows = self.result([1, 0, 1, 1, 1], [0, 20, 40, 60, 80])
        self.assertEqual(s["boundary"], 2)
        self.assertTrue(all(r["conditional_upper_ps"] == "NA" for r in rows))
        r = s["persistence"][1]
        self.assertEqual(
            (r["origins"], r["continuous"], r["intermittent"]), (2, 0.5, 1.0)
        )
        self.assertEqual(r["miss_fraction"], 0.25)
        self.assertAlmostEqual(r["exponential_scale_ps"], -40 / math.log(0.5))

    def test_sample_stride_does_not_cost_a_gap(self):
        tracker = CageTracker()
        for i in range(4):
            tracker.update(i * 10, i * 100.0, [cage()] if i in (0, 1, 3) else [])
        self.assertEqual(len(tracker.tracks), 1)
        self.assertEqual(tracker.tracks[0].lifetime_frames, 4)
        self.assertEqual(tracker.tracks[0].lifetime_time, 300.0)

    def test_rate_includes_leading_and_trailing_frames(self):
        tracker = CageTracker()
        tracker.update(0, 0, [])
        tracker.update(2, 200, [cage()])
        tracker.update(4, 600, [])
        with tempfile.TemporaryDirectory() as out:
            net = TransitionNetwork(out)
            net.build_from_tracker(tracker)
            self.assertAlmostEqual(net.total_time_ns, 0.6)
            net.write_tables()
            clone = TransitionNetwork(out)
            clone.load_from_tables(
                str(Path(out) / "03_tracking" / "cage_transition_network_edges.dat")
            )
            self.assertAlmostEqual(clone.total_time_ns, 0.6)

    def test_direction_and_undefined_time(self):
        transitions = {("open_cage", "5^12"): 7, ("5^12", "open_cage"): 2}
        self.assertEqual(pairs(transitions), [("open_cage", "5^12", 7, 2)])
        with tempfile.TemporaryDirectory() as out:
            draw(transitions, math.nan, Path(out) / "chord.png", "test")
            self.assertIn(
                "Directional counts",
                (Path(out) / "chord.svg").read_text(encoding="utf8"),
            )
