import unittest
from plip.plipcmd import cif_kind, input_stem, looks_like_cif


class CifInputFormsTest(unittest.TestCase):
    def test_cif_kind(self):
        self.assertEqual(cif_kind("a/6z19.cif"), (True, False))
        self.assertEqual(cif_kind("6Z19.MMCIF"), (True, False))
        self.assertEqual(cif_kind("6z19.cif.gz"), (True, True))
        self.assertEqual(cif_kind("1abc.pdb.gz"), (False, True))
        self.assertEqual(cif_kind("1abc.pdb"), (False, False))

    def test_input_stem(self):
        self.assertEqual(input_stem("/x/6z19.cif.gz"), "6z19")
        self.assertEqual(input_stem("/x/6z19.cif"), "6z19")
        # PDB names keep their old behaviour
        self.assertEqual(input_stem("/x/1abc.pdb.gz"), "1abc.pdb")

    def test_looks_like_cif(self):
        self.assertTrue(looks_like_cif("data_6Z19\n#\nloop_\n"))
        self.assertTrue(looks_like_cif("# comment\n\n  data_x\n"))
        self.assertFalse(looks_like_cif("HEADER    HYDROLASE\nATOM      1  N\n"))
        self.assertFalse(looks_like_cif(""))


if __name__ == "__main__":
    unittest.main()
