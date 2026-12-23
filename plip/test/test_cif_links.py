"""_struct_conn rows resolve to Open Babel residue identifiers."""
import tempfile
import unittest
from pathlib import Path

from plip.structure import cif_metadata as cm

CIF = """data_t
loop_
_atom_site.group_PDB
_atom_site.id
_atom_site.type_symbol
_atom_site.label_atom_id
_atom_site.label_alt_id
_atom_site.label_comp_id
_atom_site.label_asym_id
_atom_site.label_seq_id
_atom_site.pdbx_PDB_ins_code
_atom_site.Cartn_x
_atom_site.Cartn_y
_atom_site.Cartn_z
_atom_site.occupancy
_atom_site.auth_seq_id
_atom_site.auth_comp_id
_atom_site.auth_asym_id
_atom_site.auth_atom_id
_atom_site.pdbx_PDB_model_num
HETATM 1 Zn ZN . ZN B . ? 0.0 0.0 0.0 1.0 1 ZN A ZN 1
HETATM 2 N N1 . LIG C . ? 2.0 0.0 0.0 1.0 2 LIG A N1 1
loop_
_struct_conn.id
_struct_conn.conn_type_id
_struct_conn.ptnr1_label_asym_id
_struct_conn.ptnr1_label_comp_id
_struct_conn.ptnr1_label_seq_id
_struct_conn.ptnr1_label_atom_id
_struct_conn.ptnr1_auth_asym_id
_struct_conn.ptnr1_auth_comp_id
_struct_conn.ptnr1_auth_seq_id
_struct_conn.ptnr2_label_asym_id
_struct_conn.ptnr2_label_comp_id
_struct_conn.ptnr2_label_seq_id
_struct_conn.ptnr2_label_atom_id
_struct_conn.ptnr2_auth_asym_id
_struct_conn.ptnr2_auth_comp_id
_struct_conn.ptnr2_auth_seq_id
_struct_conn.ptnr1_symmetry
_struct_conn.ptnr2_symmetry
metalc1 metalc B ZN . ZN A ZN 1 C LIG . N1 A LIG 2 1_555 1_555
metalc2 metalc B ZN . ZN A ZN 1 C LIG . N1 A LIG 2 1_555 2_655
"""


class TestLinkPairs(unittest.TestCase):
    def test_pairs_use_ob_identifiers_and_skip_symmetry(self):
        with tempfile.TemporaryDirectory() as d:
            p = Path(d) / "t.cif"
            p.write_text(CIF)
            meta = cm.read_cif_metadata(p)
        views = [cm.ObAtomView(1, 30, "ZN", "ZN", "A", 1, (0.0, 0.0, 0.0)),
                 cm.ObAtomView(2, 7, "LIG", "N1", "B", 2, (2.0, 0.0, 0.0))]
        pairs, skipped = cm.link_residue_pairs(meta, views)
        self.assertEqual(pairs, [("metalc1", ("ZN", "A", 1),
                                  ("LIG", "B", 2))])
        self.assertEqual(skipped, 1)


if __name__ == "__main__":
    unittest.main()
