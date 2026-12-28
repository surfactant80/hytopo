"""Regression controls for hybrid auto search and guest-site recognition."""

import unittest
import numpy as np
from MDAnalysis import Universe

from .cage import analyze_cages_for_frame
from .config import CageParameters, COMPLETE_TYPES
from .neighbor import build_oo_graph, add_framework_bromide
from .test_water_cages import crystal, analyze
from .tracking import build_cage_events, TrackingParameters
from .trajectory import select_sites
from .guest import group_centres


class HybridTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        oxygen, _, box = crystal("sII")
        cage = next(
            c for c in analyze(oxygen, None, box).cages if c.cage_type == "5^12"
        )
        cls.box = box
        cls.shell = (oxygen[list(cage.nodes)] - cage.center) % box[:3]

    def search(self, oxygen, guests, **params):
        return analyze_cages_for_frame(
            0,
            oxygen,
            guests,
            self.box,
            build_oo_graph(oxygen, self.box, 3.6),
            None,
            CageParameters(**params),
            quiet=True,
        )

    def test_open_shell_requires_guest(self):
        broken = self.shell[:-1]
        site = np.zeros((1, 3))
        self.assertFalse(self.search(broken, None).cages)
        self.assertFalse(self.search(broken, site, standard_only=True).cages)
        for backend in ("auto", "python"):
            result = self.search(broken, site, ring_backend=backend)
            self.assertEqual(result.n_cages, 1)
            cage = result.cages[0]
            self.assertNotIn(cage.cage_type, COMPLETE_TYPES)
            self.assertEqual(cage.guest_id, 0)
            self.assertEqual(cage.status, "partial")
            self.assertFalse(result.empty_counts)

    def test_multiple_sites_single_cage(self):
        sites = np.array([[0.3, 0.0, 0.0], [-0.4, 0.0, 0.0]])
        result = self.search(self.shell, sites)
        self.assertEqual(result.counts, {"5^12": 1})
        self.assertEqual(result.cages[0].occupant_ids, (0, 1))
        self.assertEqual([r.status for r in result.guest_results], ["complete"] * 2)
        events = build_cage_events(
            0, 0.0, result.cages, sites, self.shell, self.box, TrackingParameters()
        )
        self.assertEqual(events[0].occupancy, "multiple")

    def test_radius_alone_does_not_assign_exterior_site(self):
        sites = np.array([[4.48, 0.0, 0.0]])
        r = self.search(self.shell, sites, standard_only=True)
        self.assertEqual(r.empty_counts, {"5^12": 1})
        self.assertEqual(
            build_cage_events(
                0, 0.0, r.cages, sites, self.shell, self.box, TrackingParameters()
            )[0].occupancy,
            "empty",
        )

    def test_separate_sites_in_one_residue_under_pbc(self):
        u = Universe.empty(4, n_residues=1, atom_resindex=[0] * 4, trajectory=True)
        u.add_TopologyAttr("names", ["A1", "A2", "B1", "B2"])
        u.add_TopologyAttr("resnames", ["TBA"])
        u.add_TopologyAttr("resids", [9])
        u.atoms.positions = [
            [19.0, 0.0, 0.0],
            [1.0, 0.0, 0.0],
            [4.0, 0.0, 0.0],
            [6.0, 0.0, 0.0],
        ]
        atoms, grouping, rows = select_sites(u, ("name A*", "name B*"))
        centers = group_centres(
            atoms.positions, grouping, np.array([20.0, 20.0, 20.0, 90.0, 90.0, 90.0])
        )
        np.testing.assert_allclose(centers[:, 0] % 20, [0.0, 5.0])
        self.assertEqual([row[3] for row in rows], [9, 9])
        with self.assertRaises(ValueError):
            select_sites(u, ("name A*", "name A1"))

    def test_bromide_has_separate_cutoff_and_no_br_br_edges(self):
        p = np.array([[0.0, 0.0, 0.0], [3.7, 0.0, 0.0], [3.8, 0.0, 0.0]])
        water = build_oo_graph(p[:1], self.box, 3.6)
        g = add_framework_bromide(water, p, self.box, 3.75)
        np.testing.assert_array_equal(g.degree, [1, 1, 0])
        self.assertEqual(water.n_atoms, 1)
