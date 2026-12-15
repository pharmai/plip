"""Offline integration tests for direct Open Babel mmCIF loading."""

import os
import unittest
from pathlib import Path
from unittest.mock import patch

from openbabel import pybel

from plip.basic import config
from plip.structure.preparation import PDBComplex


class TestDirectMmcifOpenBabel(unittest.TestCase):
    def setUp(self):
        settings = {
            "MODEL": 1,
            "PEPTIDES": [],
            "INTRA": None,
            "CHAINS": None,
            "REGIONS": None,
            "ALTLOC": False,
            "DNARECEPTOR": False,
            "KEEPMOD": False,
            "NOHYDRO": False,
            "BREAKCOMPOSITE": False,
            "NOPDBCANMAP": False,
        }
        config_patch = patch.multiple(config, **settings)
        config_patch.start()
        self.addCleanup(config_patch.stop)

    def complex_cif(self):
        value = os.environ.get("PLIP_COMPLEX_CIF")
        if not value:
            self.skipTest("Set PLIP_COMPLEX_CIF to the local model.cif")
        path = Path(value)
        self.assertTrue(path.is_file(), f"Fixture not found: {path}")
        return str(path)

    def test_rejects_unsupported_model_option(self):
        config.MODEL = 2
        with self.assertRaisesRegex(ValueError, "model selection"):
            PDBComplex().load_mmcif_openbabel("unused.cif")

    def test_model_cif_loads_and_analyzes(self):
        path = self.complex_cif()
        original = next(pybel.readfile("mcif", path))
        before = original.OBMol.NumAtoms()

        mol = PDBComplex()
        mol.load_mmcif_openbabel(path)

        self.assertGreater(mol.protcomplex.OBMol.NumAtoms(), before)
        self.assertTrue(
            any(lig.hetid == "LIG_AH" for lig in mol.ligands),
            "Expected LIG_AH from the supplied model.cif",
        )

        # The mapping is to Open Babel indices, not CIF atom-site IDs.
        self.assertEqual(mol.Mapper.proteinmap[1], 1)
        self.assertEqual(mol.Mapper.reversed_proteinmap[1], 1)

        mol.analyze()
        self.assertIn("LIG_AH:A:0", mol.interaction_sets)
        site = mol.interaction_sets["LIG_AH:A:0"]
        self.assertGreater(
            len(site.hbonds_ldon) + len(site.hbonds_pdon), 0,
            "Expected hydrogen bonds for the supplied model.cif",
        )

    def test_nohydro_does_not_add_atoms(self):
        path = self.complex_cif()
        original = next(pybel.readfile("mcif", path))
        before = original.OBMol.NumAtoms()

        config.NOHYDRO = True
        mol = PDBComplex()
        mol.load_mmcif_openbabel(path)
        self.assertEqual(mol.protcomplex.OBMol.NumAtoms(), before)


if __name__ == "__main__":
    unittest.main()
