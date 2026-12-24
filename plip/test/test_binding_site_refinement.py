"""Unit tests for binding-site atom refinement.

Synthetic atoms are used to compare the selected atoms and residue minima
with a scalar distance calculation. These tests do not load a PDB file,
exercise the full interaction-analysis pipeline, or measure performance.
"""

import unittest
from types import SimpleNamespace
from unittest.mock import patch

from plip.basic.supplemental import euclidean3d
from plip.structure import preparation


class BindingSiteRefinementTestCase(unittest.TestCase):
    @staticmethod
    def atom(index, coords, resnum, chain, restype):
        return SimpleNamespace(
            idx=index,
            coords=coords,
            resnum=resnum,
            chain=chain,
            restype=restype,
        )

    def test_matches_scalar_reference(self) -> None:
        """Compare refinement against scalar distances for all candidates.

        With two ligand atoms and a 5 A cutoff, this checks selection
        below, at, and above the cutoff, while preserving candidate order.
        It checks the nearest ligand atom, the minimum across atoms in
        the same residue, and minima for residues outside the cutoff.
        Distances are compared with a tolerance of 1e-9 A.
        """
        cutoff = 5.0
        ligands = [
            self.atom(101, (0.0, 0.0, 0.0), 1, "L", "LIG"),
            self.atom(102, (20.0, 0.0, 0.0), 1, "L", "LIG"),
        ]
        candidates = [
            # Two candidates in the same residue.
            self.atom(1, (4.0, 0.0, 0.0), 10, "A", "ALA"),
            self.atom(2, (2.0, 0.0, 0.0), 10, "A", "ALA"),
            # Below, exactly at, and above the cutoff.
            self.atom(3, (0.0, 4.999999, 0.0), 11, "A", "GLY"),
            self.atom(4, (0.0, 5.0, 0.0), 12, "A", "SER"),
            self.atom(5, (0.0, 5.000001, 0.0), 13, "A", "THR"),
            # This candidate is closest to the second ligand atom.
            self.atom(6, (21.0, 0.0, 0.0), 14, "B", "LYS"),
            # Outside the cutoff, but still present in residue minima.
            self.atom(7, (0.0, 8.0, 0.0), 15, "B", "ASP"),
            # A distance involving all three coordinates.
            self.atom(8, (1.0, 2.0, 2.0), 16, "B", "VAL"),
        ]

        expected_ids = []
        expected_min_dist = {}

        for atom in candidates:
            distance = min(
                euclidean3d(atom.coords, ligand.coords)
                for ligand in ligands
            )
            if distance <= cutoff:
                expected_ids.append(atom.idx)

            residue = f"{atom.resnum}{atom.chain}"
            previous = expected_min_dist.get(residue)
            if previous is None or distance < previous[0]:
                expected_min_dist[residue] = (distance, atom.restype)

        # Production code reads residue properties from Pybel atoms.
        # Patch those lookups so lightweight synthetic atoms can be used.
        with (
            patch.object(
                preparation, "whichresnumber",
                side_effect=lambda atom: atom.resnum,
            ),
            patch.object(
                preparation, "whichchain",
                side_effect=lambda atom: atom.chain,
            ),
            patch.object(
                preparation, "whichrestype",
                side_effect=lambda atom: atom.restype,
            ),
        ):
            selected, min_dist = preparation._refine_binding_site(
                candidates, ligands, cutoff
            )

        self.assertEqual(expected_ids, [1, 2, 3, 4, 6, 8])
        self.assertEqual([atom.idx for atom in selected], expected_ids)
        self.assertEqual(set(min_dist), set(expected_min_dist))
        self.assertIn("15B", min_dist)

        for residue, (expected_distance, expected_type) in expected_min_dist.items():
            actual_distance, actual_type = min_dist[residue]
            self.assertEqual(actual_type, expected_type)
            self.assertAlmostEqual(
                actual_distance, expected_distance, delta=1e-9
            )

    def test_no_candidate_atoms(self) -> None:
        """No candidates produce empty results for a nonempty ligand."""
        ligand = self.atom(101, (0.0, 0.0, 0.0), 1, "L", "LIG")
        selected, min_dist = preparation._refine_binding_site(
            [], [ligand], 5.0
        )
        self.assertEqual(selected, [])
        self.assertEqual(min_dist, {})
