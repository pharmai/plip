import os
import tempfile
import unittest

from gemmi import cif

from plip.structure.cif_metadata import (
    NormalizePolicy, normalize_cif, precheck_cif)

FIXTURE = """data_test
loop_
_atom_site.group_PDB
_atom_site.id
_atom_site.type_symbol
_atom_site.label_atom_id
_atom_site.label_alt_id
_atom_site.label_comp_id
_atom_site.label_asym_id
_atom_site.label_entity_id
_atom_site.label_seq_id
_atom_site.pdbx_PDB_ins_code
_atom_site.Cartn_x
_atom_site.Cartn_y
_atom_site.Cartn_z
_atom_site.occupancy
_atom_site.B_iso_or_equiv
_atom_site.auth_seq_id
_atom_site.auth_comp_id
_atom_site.auth_asym_id
_atom_site.auth_atom_id
_atom_site.pdbx_PDB_model_num
ATOM 1  C CA . CYS A 1 3 ? 0.0 1.5 1.0 1.00 10.0 3 CYS A CA 1
ATOM 2  C CB . CYS A 1 3 ? 0.0 1.0 0.5 1.00 10.0 3 CYS A CB 1
ATOM 3  S SG A CYS A 1 3 ? 0.0 0.0 0.0 0.40 10.0 3 CYS A SG 1
ATOM 4  S SG B CYS A 1 3 ? 0.0 0.0 3.0 0.60 10.0 3 CYS A SG 1
ATOM 5  C CA . CYS A 1 8 ? 2.0 1.5 1.0 1.00 10.0 8 CYS A CA 1
ATOM 6  C CB . CYS A 1 8 ? 2.0 1.0 0.5 1.00 10.0 8 CYS A CB 1
ATOM 7  S SG A CYS A 1 8 ? 2.05 0.0 0.0 0.40 10.0 8 CYS A SG 1
ATOM 8  S SG B CYS A 1 8 ? 2.05 0.0 3.0 0.60 10.0 8 CYS A SG 1
#
_struct_conn.id disulf1
_struct_conn.conn_type_id disulf
_struct_conn.ptnr1_label_asym_id A
_struct_conn.ptnr1_label_comp_id CYS
_struct_conn.ptnr1_label_seq_id 3
_struct_conn.ptnr1_label_atom_id SG
_struct_conn.pdbx_ptnr1_label_alt_id A
_struct_conn.ptnr1_auth_asym_id A
_struct_conn.ptnr1_auth_comp_id CYS
_struct_conn.ptnr1_auth_seq_id 3
_struct_conn.ptnr1_symmetry 1_555
_struct_conn.ptnr2_label_asym_id A
_struct_conn.ptnr2_label_comp_id CYS
_struct_conn.ptnr2_label_seq_id 8
_struct_conn.ptnr2_label_atom_id SG
_struct_conn.pdbx_ptnr2_label_alt_id A
_struct_conn.ptnr2_auth_asym_id A
_struct_conn.ptnr2_auth_comp_id CYS
_struct_conn.ptnr2_auth_seq_id 8
_struct_conn.ptnr2_symmetry 1_555
"""


class SingleRowStructConnTest(unittest.TestCase):

    def test_single_row_link_with_altlocs(self) -> None:
        """A one-row _struct_conn naming altloc A must be normalized like a
        loop: converted, conformer A kept, link alt id cleared."""
        with tempfile.TemporaryDirectory() as d:
            src, dst = os.path.join(d, "in.cif"), os.path.join(d, "out.cif")
            with open(src, "w") as handle:
                handle.write(FIXTURE)
            # sanity: the fixture really is in key-value form
            block = cif.read(src).sole_block()
            self.assertIsNone(block.find_loop("_struct_conn.id").get_loop())

            report = normalize_cif(
                src, dst, NormalizePolicy(True, True, True, True, True))
            self.assertTrue(report.struct_conn_looped)
            self.assertEqual(report.links_alt_cleared, 2)
            self.assertEqual(report.links_dropped, 0)

            out = cif.read(dst).sole_block()
            self.assertIsNotNone(out.find_loop("_struct_conn.id").get_loop())
            alt_ids = [str(v) for v in
                       out.find_values("_struct_conn.pdbx_ptnr1_label_alt_id")]
            self.assertEqual(alt_ids, ["?"])
            # the linked conformer A (z = 0.0) was kept, not the B conformer
            names = list(out.find_values("_atom_site.label_atom_id"))
            z = [float(v) for v in out.find_values("_atom_site.Cartn_z")]
            sg_z = [zz for n, zz in zip(names, z) if str(n) == "SG"]
            self.assertEqual(sg_z, [0.0, 0.0])

            precheck_cif(dst)   # must not raise LINK_UNRESOLVED


if __name__ == "__main__":
    unittest.main()

