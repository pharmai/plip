"""Loader test for --cif-normalize on a real fixture (uppercase ZN)."""
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

from openbabel import pybel

from plip.basic import config
from plip.structure.preparation import PDBComplex

CIF = Path(__file__).resolve().parent / "cif" / "1J2X.cif"


@unittest.skipUnless(CIF.is_file(), "fixture missing")
class TestCifNormalizeLoader(unittest.TestCase):
    def test_default_refuses_uppercase_zinc(self):
        with patch.object(config, "CIF_NORMALIZE", False):
            with self.assertRaises(ValueError) as ctx:
                PDBComplex().load_mmcif_openbabel(str(CIF))
        self.assertIn("OB_ELEMENT_UNRECOGNIZED", str(ctx.exception))

    def test_normalize_loads_and_keeps_copy(self):
        with tempfile.TemporaryDirectory() as out, \
                patch.object(config, "CIF_NORMALIZE", True):
            cplx = PDBComplex()
            cplx.output_path = out
            cplx.load_mmcif_openbabel(str(CIF))
            copy = Path(out) / "1J2X_normalized.cif"
            self.assertTrue(copy.is_file())
            self.assertEqual(cplx.sourcefiles["cifcomplex"], str(copy))
            self.assertEqual(cplx.sourcefiles["filename"], "1J2X.cif")
            zero = [a for a in pybel.ob.OBMolAtomIter(cplx.protcomplex.OBMol)
                    if a.GetAtomicNum() == 0]
            self.assertEqual(zero, [])


if __name__ == "__main__":
    unittest.main()
