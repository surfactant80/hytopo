"""Vacancy controls using the bundled periodic reference crystals."""

from pathlib import Path
import unittest

import numpy as np
from MDAnalysis import Universe

from .cage import analyze_cages_for_frame
from .config import CageParameters
from .hop import (
    _real_l3_correlations,
    calc_q3m_all_vectorized,
    calc_pair_correlations_vectorized,
)
from .neighbor import build_oo_graph


def crystal(name):
    u = Universe(str(Path(__file__).parent / "ideal_crystal" / f"{name}.pdb"))
    return (
        u.select_atoms("name OW or element O").positions.astype(float),
        u.select_atoms("element C").positions.astype(float),
        u.dimensions.astype(float),
    )


def analyze(o, guests, box, **kwargs):
    graph = build_oo_graph(o, box, 3.6)
    return analyze_cages_for_frame(
        0,
        o,
        guests,
        box,
        graph,
        None,
        CageParameters(search="water", **kwargs),
        quiet=True,
    )


class WaterSearchTests(unittest.TestCase):
    def test_sii_large_guests_only(self):
        o, guests, box = crystal("sII")
        full = analyze(o, guests, box)
        self.assertEqual(full.counts, {"5^12": 16, "5^12_6^4": 8})
        self.assertFalse(full.empty_counts)
        large = [c.guest_id for c in full.cages if c.cage_type == "5^12_6^4"]
        self.assertEqual(len(set(large)), 8)
        for selected in (guests[large], None):
            result = analyze(o, selected, box)
            self.assertEqual(
                result.empty_counts, full.counts if selected is None else {"5^12": 16}
            )
            self.assertEqual(
                [(c.cage_type, c.nodes, c.center) for c in result.cages],
                [(c.cage_type, c.nodes, c.center) for c in full.cages],
            )

    def test_single_empty_shell_and_broken_control(self):
        o, _, box = crystal("sII")
        c = next(c for c in analyze(o, None, box).cages if c.cage_type == "5^12")
        # Translate the cage centre onto a periodic corner.
        shell = (o[list(c.nodes)] - c.center) % box[:3]
        result = analyze(shell, None, box, ring_backend="python")
        self.assertEqual(result.empty_counts, {"5^12": 1})
        self.assertEqual(len(result.cages[0].edges), 30)
        self.assertEqual(result.cages[0].guest_id, -1)
        self.assertFalse(analyze(shell[:-1], None, box).cages)
        self.assertFalse(analyze(shell, np.array([box[:3] - 0.1]), box).empty_counts)

    def test_si_and_sh(self):
        for phase, expected in [
            ("sI", {"5^12": 16, "5^12_6^2": 48}),
            ("sH", {"5^12": 24, "4^3_5^6_6^3": 16, "5^12_6^8": 8}),
        ]:
            o, g, b = crystal(phase)
            result = analyze(o, g, b)
            self.assertEqual(result.counts, expected)
            self.assertEqual(
                result.empty_counts, {"5^12_6^8": 8} if phase == "sH" else {}
            )

    def test_real_harmonics_match_complex_reference(self):
        rng = np.random.default_rng(14)
        vectors = rng.normal(size=(100, 4, 3))
        indices = np.arange(400).reshape(-1, 4)
        indices[0, 0] = -1
        pairs = rng.integers(100, size=(500, 2))
        ref = calc_q3m_all_vectorized(indices, vectors, 1e-12)
        np.testing.assert_allclose(
            _real_l3_correlations(indices, vectors, pairs, 1e-12),
            calc_pair_correlations_vectorized(*ref, pairs, 1e-12),
            atol=1e-12,
            rtol=1e-12,
        )
