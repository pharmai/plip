"""Tests for direct CIF to PyMOL atom mapping and visualization."""

import os
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path
from types import SimpleNamespace

try:
    import pymol
except ImportError:
    pymol = None


@unittest.skipIf(pymol is None, "PyMOL is not installed")
class TestCifAtomMapping(unittest.TestCase):
    def setUp(self):
        from plip.visualization.visualize import _map_cif_atoms
        self.map_atoms = _map_cif_atoms

    @staticmethod
    def atom(index, symbol, coord, alt=""):
        return SimpleNamespace(
            index=index, symbol=symbol, coord=coord, alt=alt
        )

    def test_reordered_atoms(self):
        source = [
            (1, "C", (0.0, 0.0, 0.0)),
            (2, "N", (1.0, 0.0, 0.0)),
        ]
        target = [
            self.atom(1, "N", (1.0, 0.0, 0.0)),
            self.atom(2, "C", (0.0, 0.0, 0.0)),
        ]
        self.assertEqual(self.map_atoms(source, target), {2: 1, 1: 2})

    def test_ambiguous_coordinates_are_rejected(self):
        source = [
            (1, "C", (0.0, 0.0, 0.0)),
            (2, "C", (0.001, 0.0, 0.0)),
        ]
        target = [
            self.atom(1, "C", (0.0, 0.0, 0.0)),
            self.atom(2, "C", (0.001, 0.0, 0.0)),
        ]
        with self.assertRaisesRegex(ValueError, "matches"):
            self.map_atoms(source, target)

    def test_alternate_location_is_rejected(self):
        source = [(1, "C", (0.0, 0.0, 0.0))]
        target = [self.atom(1, "C", (0.0, 0.0, 0.0), alt="A")]
        with self.assertRaisesRegex(ValueError, "alternate"):
            self.map_atoms(source, target)

    def test_missing_atom_is_rejected(self):
        source = [(1, "C", (0.0, 0.0, 0.0))]
        target = [self.atom(1, "C", (1.0, 0.0, 0.0))]
        with self.assertRaisesRegex(ValueError, "0 PyMOL"):
            self.map_atoms(source, target)

@unittest.skipIf(pymol is None, "PyMOL is not installed")
class TestCifVisualizationIntegration(unittest.TestCase):
    def test_cli_creates_session_with_ligand_and_hbonds(self):
        value = os.environ.get("PLIP_COMPLEX_CIF")
        if not value:
            self.skipTest("Set PLIP_COMPLEX_CIF to the local model.cif")

        cif = Path(value).resolve()
        self.assertTrue(cif.is_file(), f"Fixture not found: {cif}")

        with tempfile.TemporaryDirectory(prefix="plip_cif_pymol_") as tmp:
            result = subprocess.run(
                [
                    sys.executable, "-m", "plip.plipcmd",
                    "-f", str(cif), "-y", "--maxthreads", "1",
                    "-o", tmp,
                ],
                capture_output=True,
                text=True,
            )
            self.assertEqual(
                result.returncode,
                0,
                f"stdout:\n{result.stdout}\nstderr:\n{result.stderr}",
            )

            sessions = list(Path(tmp).glob("*.pse"))
            self.assertEqual(
                len(sessions),
                1,
                f"Expected one session; found {sessions}\n{result.stderr}",
            )

            pymol.finish_launching(["pymol", "-cq"])
            from pymol import cmd

            cmd.reinitialize()
            cmd.load(str(sessions[0]))

            self.assertEqual(cmd.count_atoms("Ligand_LIG_AH"), 44)
            self.assertIn("HBonds", cmd.get_names("objects"))
            self.assertGreater(cmd.count_atoms("HBondDonor-P"), 0)
            self.assertGreater(cmd.count_atoms("HBondAccept-L"), 0)

if __name__ == "__main__":
    unittest.main()
