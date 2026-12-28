"""Modified residues are read from _pdbx_struct_mod_residue."""
import tempfile
import unittest
from pathlib import Path

from plip.structure.preparation import _read_mmcif_modres

LOOP = """data_t
loop_
_pdbx_struct_mod_residue.id
_pdbx_struct_mod_residue.label_comp_id
_pdbx_struct_mod_residue.parent_comp_id
1 FVA VAL
2 MSE MET
"""
SINGLE = """data_t
_pdbx_struct_mod_residue.id 1
_pdbx_struct_mod_residue.label_comp_id FVA
_pdbx_struct_mod_residue.parent_comp_id VAL
"""
NONE = "data_t\n_entry.id T\n"


class TestCifModres(unittest.TestCase):
    def read(self, text):
        with tempfile.TemporaryDirectory() as d:
            p = Path(d) / "t.cif"
            p.write_text(text)
            return _read_mmcif_modres(p)

    def test_loop(self):
        self.assertEqual(self.read(LOOP), {"FVA", "MSE"})

    def test_single_row(self):
        self.assertEqual(self.read(SINGLE), {"FVA"})

    def test_absent(self):
        self.assertEqual(self.read(NONE), set())


if __name__ == "__main__":
    unittest.main()
