import unittest
from pathlib import Path

from plip.structure import cif_metadata as cm

CIF_DIR = Path(__file__).resolve().parent / "cif"

HEADER = """data_t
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
_atom_site.auth_seq_id
_atom_site.auth_comp_id
_atom_site.auth_asym_id
_atom_site.auth_atom_id
_atom_site.pdbx_PDB_model_num
"""
ROWS = """ATOM   1 N  N  . GLY A 1 ? 0.000 0.000 0.000 445  GLY A N  1
ATOM   2 C  CA . GLY A 1 ? 1.000 0.000 0.000 445  GLY A CA 1
HETATM 3 ZN ZN . ZN  B . ? 5.000 0.000 0.000 1000 ZN  A ZN 1
HETATM 4 CA CA . CA  C . ? 9.000 0.000 0.000 1001 CA  A CA 1
"""


def write(tmp, text, name="t.cif"):
    p = Path(tmp) / name
    p.write_text(text)
    return p


class MetadataTests(unittest.TestCase):
    def setUp(self):
        import tempfile
        self._d = tempfile.TemporaryDirectory()
        self.addCleanup(self._d.cleanup)
        self.tmp = self._d.name

    def read(self, rows=ROWS, extra="", **kw):
        return cm.read_cif_metadata(write(self.tmp, HEADER + rows + extra), **kw)

    def test_label_and_auth_ids_both_retained(self):
        m = self.read()
        gly, zn = m.atoms[0], m.atoms[2]
        self.assertEqual((gly.label_seq, gly.auth_seq), (1, 445))
        self.assertIsNone(zn.label_seq)
        self.assertEqual((zn.label_asym, zn.auth_asym), ("B", "A"))
        self.assertEqual([a.atom_site_id for a in m.atoms], ["1", "2", "3", "4"])

    def test_element_comes_from_type_symbol_not_atom_name(self):
        z = [a.atomic_num for a in self.read().atoms]
        self.assertEqual(z, [7, 6, 30, 20])  # alpha-C 'CA' is carbon, ion CA is Ca

    def test_unknown_symbol_is_error(self):
        rows = ROWS.replace("HETATM 3 ZN", "HETATM 3 Qq")
        codes = {i.code for i in self.read(rows).issues}
        self.assertIn("CIF_ELEMENT_UNRECOGNIZED", codes)

    def test_altloc_is_error_under_strict_policy(self):
        rows = ROWS.replace("C  CA . GLY", "C  CA A GLY")
        codes = {i.code: i.severity for i in cm.check_supported(self.read(rows))}
        self.assertEqual(codes["ALTLOC_PRESENT"], "error")
        with self.assertRaises(cm.UnsupportedCifError):
            cm.raise_if_errors(cm.check_supported(self.read(rows)))

    def test_missing_model_raises(self):
        with self.assertRaises(ValueError):
            self.read(model=2)

    def test_missing_atom_site_raises(self):
        with self.assertRaises(ValueError):
            cm.read_cif_metadata(write(self.tmp, "data_t\n_entry.id X\n"))

    def test_input_file_unchanged(self):
        p = write(self.tmp, HEADER + ROWS)
        before = p.read_bytes()
        cm.check_supported(cm.read_cif_metadata(p))
        self.assertEqual(p.read_bytes(), before)

    def test_divergence_codes_for_label_auth_mismatch(self):
        sev = {i.code: i.severity for i in cm.check_supported(self.read())}
        self.assertEqual(sev["POLYMER_NUMBERING_DIVERGES"], "warning")
        self.assertEqual(sev["HETERO_CHAIN_ID_DIVERGES"], "info")
        self.assertNotIn("POLYMER_CHAIN_ID_DIVERGES", sev)

    def test_ob_chain_letters_match_when_asyms_in_alphabetical_order(self):
        m = self.read()
        self.assertEqual(cm.expected_ob_chains(m),
                         {"A": "A", "B": "B", "C": "C"})
        codes = {i.code for i in cm.check_supported(m)}
        self.assertNotIn("OB_CHAIN_ORDINAL_DIFFERS", codes)

    def test_ob_chain_letters_follow_first_appearance(self):
        rows = (ROWS.replace("GLY A 1", "GLY Z 1")
                    .replace("ZN  B .", "ZN  Y .")
                    .replace("CA  C .", "CA  X ."))
        m = self.read(rows)
        self.assertEqual(cm.expected_ob_chains(m),
                         {"Z": "A", "Y": "B", "X": "C"})
        sev = {i.code: i.severity for i in cm.check_supported(m)}
        self.assertEqual(sev["OB_CHAIN_ORDINAL_DIFFERS"], "warning")

    def test_more_than_26_asyms_overflow_open_babel_chain_letters(self):
        import string
        names = list(string.ascii_uppercase) + ["AA"]
        rows = "".join(
            f"HETATM {i + 1} O O . HOH {n} . ? {i}.000 0.000 0.000 "
            f"{i + 1} HOH A O 1\n"
            for i, n in enumerate(names))
        sev = {i.code: i.severity for i in cm.check_supported(self.read(rows))}
        self.assertEqual(sev["OB_CHAIN_ORDINAL_OVERFLOW"], "error")

    def test_hetatm_with_standard_residue_name_is_flagged(self):
        rows = ROWS.replace("ATOM   1 N  N  . GLY", "HETATM 1 N  N  . GLY")
        sev = {i.code: i.severity for i in cm.check_supported(self.read(rows))}
        self.assertEqual(sev["HETATM_STANDARD_RESIDUE"], "warning")
        codes = {i.code for i in cm.check_supported(self.read())}
        self.assertNotIn("HETATM_STANDARD_RESIDUE", codes)

    def test_chain_request_consistent_polymer_chain_is_accepted(self):
        self.assertEqual(cm.check_chain_request(self.read(), ["A"]), [])

    def test_chain_request_for_non_polymer_chain_is_refused(self):
        issues = cm.check_chain_request(self.read(), ["B"])
        self.assertEqual([(i.code, i.severity) for i in issues],
                         [("CHAIN_REQUEST_UNKNOWN", "error")])

    def test_chain_request_refused_when_label_and_author_are_swapped(self):
        rows = (
            "ATOM   1 N  N  . GLY A 1 ? 0.000 0.000 0.000 10 GLY B N 1\n"
            "ATOM   2 N  N  . GLY B 1 ? 3.000 0.000 0.000 10 GLY A N 1\n")
        m = self.read(rows)
        for chain in ("A", "B"):
            issues = cm.check_chain_request(m, [chain])
            self.assertEqual([(i.code, i.severity) for i in issues],
                             [("CHAIN_REQUEST_AMBIGUOUS", "error")])

    def test_short_non_nucleotide_names_are_info(self):
        found = [i for i in cm.check_supported(self.read())
                 if i.code == "OB_RESIDUE_NAME_UNRECOGNIZED"]
        self.assertEqual([i.severity for i in found], ["info"])  # ZN, CA

    def test_short_nucleotide_names_are_warning(self):
        rows = ROWS + ("ATOM   5 P  P  . DA  D 1 ? 20.000 0.000 0.000 "
                       "1 DA  D P  1\n")
        found = [i for i in cm.check_supported(self.read(rows))
                 if i.code == "OB_RESIDUE_NAME_UNRECOGNIZED"]
        self.assertEqual(sorted(i.severity for i in found),
                         ["info", "warning"])

    NORM_CIF = """data_t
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
_atom_site.auth_asym_id
_atom_site.pdbx_PDB_model_num
ATOM 1 N N . SER A 1 ? 0.0 0.0 0.0 1.00 1 A 1
ATOM 2 O OG A SER A 1 ? 1.0 0.0 0.0 0.30 1 A 1
ATOM 3 O OG B SER A 1 ? 1.5 0.0 0.0 0.70 1 A 1
HETATM 4 ZN ZN . ZN B . ? 5.0 0.0 0.0 1.00 100 A 1
"""

    def _normalize(self, policy):
        import tempfile
        from pathlib import Path
        import gemmi
        with tempfile.TemporaryDirectory() as d:
            src, dst = Path(d) / "in.cif", Path(d) / "out.cif"
            src.write_text(self.NORM_CIF)
            before = src.read_text()
            rep = cm.normalize_cif(src, dst, policy)
            self.assertEqual(src.read_text(), before)   # input untouched
            b = gemmi.cif.read(str(dst)).sole_block()
            get = lambda t: list(b.find_values("_atom_site." + t))
            return rep, get("id"), get("type_symbol"), get("label_alt_id")

    def test_normalize_default_policy_changes_nothing(self):
        rep, ids, types, alts = self._normalize(cm.NormalizePolicy())
        self.assertEqual((ids, types), (["1", "2", "3", "4"],
                                        ["N", "O", "O", "ZN"]))
        self.assertEqual(rep.rows_out, 4)

    def test_normalize_fixes_element_case(self):
        rep, ids, types, alts = self._normalize(
            cm.NormalizePolicy(fix_element_case=True))
        self.assertEqual(types, ["N", "O", "O", "Zn"])
        self.assertEqual(rep.element_changes, {"ZN->Zn": 1})
        self.assertEqual(ids, ["1", "2", "3", "4"])

    def test_normalize_keeps_highest_occupancy_altloc(self):
        rep, ids, types, alts = self._normalize(
            cm.NormalizePolicy(resolve_altlocs=True))
        self.assertEqual(ids, ["1", "3", "4"])          # B (0.70) beats A (0.30)
        self.assertEqual(set(alts), {"."})
        self.assertEqual((rep.altloc_rows_dropped, rep.rows_out), (1, 3))

    def test_normalize_prefers_linked_altloc(self):
        import tempfile
        from pathlib import Path
        import gemmi
        NL = chr(10)
        head = self.NORM_CIF.split("ATOM 1 N")[0]
        atoms = [
            "ATOM 1 N N . SER A 1 ? 0.0 0.0 0.0 1.00 1 A 1",
            "ATOM 2 O OG A SER A 1 ? 1.0 0.0 0.0 0.70 1 A 1",
            "ATOM 3 O OG B SER A 1 ? 1.5 0.0 0.0 0.30 1 A 1",
            "HETATM 4 P P . PO4 B . ? 2.0 0.0 0.0 1.00 100 A 1",
        ]
        conn = [
            "loop_",
            "_struct_conn.id",
            "_struct_conn.ptnr1_label_asym_id",
            "_struct_conn.ptnr1_label_seq_id",
            "_struct_conn.ptnr1_auth_seq_id",
            "_struct_conn.pdbx_ptnr1_label_alt_id",
            "_struct_conn.ptnr2_label_asym_id",
            "_struct_conn.ptnr2_label_seq_id",
            "_struct_conn.ptnr2_auth_seq_id",
            "_struct_conn.pdbx_ptnr2_label_alt_id",
            "covale1 A 1 1 B B . 100 ?",
            "dummy A 1 1 ? B . 100 ?",
        ]
        text = head + NL.join(atoms) + NL + NL.join(conn) + NL
        with tempfile.TemporaryDirectory() as d:
            src, dst = Path(d) / "in.cif", Path(d) / "out.cif"
            src.write_text(text)
            rep = cm.normalize_cif(
                src, dst, cm.NormalizePolicy(resolve_altlocs=True))
            b = gemmi.cif.read(str(dst)).sole_block()
            ids = list(b.find_values("_atom_site.id"))
            alts = list(b.find_values("_struct_conn.pdbx_ptnr1_label_alt_id"))
        self.assertEqual(ids, ["1", "3", "4"])      # B kept despite 0.30
        self.assertEqual(alts, ["?", "?"])
        self.assertEqual((rep.link_conformers_preferred,
                          rep.links_alt_cleared), (1, 1))

    def test_normalize_drops_link_to_dropped_altloc(self):
        import tempfile
        from pathlib import Path
        import gemmi
        NL = chr(10)
        head = self.NORM_CIF.split("ATOM 1 N")[0]
        atoms = [
            "ATOM 1 N N . SER A 1 ? 0.0 0.0 0.0 1.00 1 A 1",
            "ATOM 2 O OG A SER A 1 ? 1.0 0.0 0.0 0.70 1 A 1",
            "ATOM 3 O OG B SER A 1 ? 1.5 0.0 0.0 0.30 1 A 1",
            "HETATM 4 P P . PO4 B . ? 2.0 0.0 0.0 1.00 100 A 1",
        ]
        conn = [
            "loop_",
            "_struct_conn.id",
            "_struct_conn.ptnr1_label_asym_id",
            "_struct_conn.ptnr1_label_seq_id",
            "_struct_conn.ptnr1_auth_seq_id",
            "_struct_conn.pdbx_ptnr1_label_alt_id",
            "_struct_conn.ptnr2_label_asym_id",
            "_struct_conn.ptnr2_label_seq_id",
            "_struct_conn.ptnr2_auth_seq_id",
            "_struct_conn.pdbx_ptnr2_label_alt_id",
            "c_a A 1 1 A B . 100 ?",
            "c_b A 1 1 B B . 100 ?",
        ]
        text = head + NL.join(atoms) + NL + NL.join(conn) + NL
        with tempfile.TemporaryDirectory() as d:
            src, dst = Path(d) / "in.cif", Path(d) / "out.cif"
            src.write_text(text)
            rep = cm.normalize_cif(
                src, dst, cm.NormalizePolicy(resolve_altlocs=True))
            b = gemmi.cif.read(str(dst)).sole_block()
            ids = list(b.find_values("_atom_site.id"))
            links = list(b.find_values("_struct_conn.id"))
        self.assertEqual(ids, ["1", "2", "4"])      # A (0.70) kept
        self.assertEqual(links, ["c_a"])            # link to B removed
        self.assertEqual(rep.links_dropped, 1)

    def test_normalize_strips_hydrogens_but_keeps_mercury(self):
        import tempfile
        from pathlib import Path
        import gemmi
        NL = chr(10)
        head = self.NORM_CIF.split("ATOM 1 N")[0]
        atoms = [
            "ATOM 1 N N . SER A 1 ? 0.0 0.0 0.0 1.00 1 A 1",
            "ATOM 2 H H . SER A 1 ? 0.5 0.0 0.0 1.00 1 A 1",
            "ATOM 3 D D1 . SER A 1 ? 0.0 0.5 0.0 1.00 1 A 1",
            "HETATM 4 HG HG . HG B . ? 5.0 0.0 0.0 1.00 100 A 1",
        ]
        with tempfile.TemporaryDirectory() as d:
            src, dst = Path(d) / "in.cif", Path(d) / "out.cif"
            src.write_text(head + NL.join(atoms) + NL)
            rep = cm.normalize_cif(
                src, dst, cm.NormalizePolicy(strip_hydrogens=True))
            b = gemmi.cif.read(str(dst)).sole_block()
            ids = list(b.find_values("_atom_site.id"))
        self.assertEqual(ids, ["1", "4"])
        self.assertEqual((rep.hydrogens_removed, rep.rows_out), (2, 2))
        self.assertIn("2 hydrogen rows removed", rep.summary())

    def test_normalize_relabels_to_author_ids(self):
        import tempfile
        from pathlib import Path
        import gemmi
        with tempfile.TemporaryDirectory() as d:
            src, dst = Path(d) / "in.cif", Path(d) / "out.cif"
            src.write_text(self.NORM_CIF)
            rep = cm.normalize_cif(
                src, dst, cm.NormalizePolicy(relabel_author_ids=True))
            b = gemmi.cif.read(str(dst)).sole_block()
            asym = list(b.find_values("_atom_site.label_asym_id"))
            seq = list(b.find_values("_atom_site.label_seq_id"))
        self.assertEqual(asym, ["A", "A", "A", "A"])    # ZN joins chain A
        self.assertEqual(seq, ["1", "1", "1", "100"])   # real hetero number
        self.assertEqual(rep.chain_relabel, {"A": "A"})
        self.assertEqual(rep.rows_relabeled, 1)
        self.assertIn("author-ID relabel", rep.summary())

    def test_normalize_renumbers_insertion_codes(self):
        import tempfile
        from pathlib import Path
        import gemmi
        NL = chr(10)
        head = self.NORM_CIF.split("ATOM 1 N")[0]
        atoms = [
            "ATOM 1 N N . SER A 1 ? 0.0 0.0 0.0 1.00 1 A 1",
            "ATOM 2 N N . SER A 2 A 5.0 0.0 0.0 1.00 1 A 1",
        ]
        with tempfile.TemporaryDirectory() as d:
            src, dst = Path(d) / "in.cif", Path(d) / "out.cif"
            src.write_text(head + NL.join(atoms) + NL)
            rep = cm.normalize_cif(src, dst, cm.NormalizePolicy(
                relabel_author_ids=True, renumber_insertions=True))
            b = gemmi.cif.read(str(dst)).sole_block()
            lab = list(b.find_values("_atom_site.label_seq_id"))
            auth = list(b.find_values("_atom_site.auth_seq_id"))
            ins = list(b.find_values("_atom_site.pdbx_PDB_ins_code"))
        self.assertEqual(lab, ["1", "2"])
        self.assertEqual(auth, ["1", "2"])
        self.assertEqual(ins, ["?", "?"])
        self.assertEqual(rep.insertions_renumbered, 1)
        self.assertIn("insertion-code", rep.summary())

    def test_polymer_chain_divergence(self):
        rows = ROWS.replace("445  GLY A", "445  GLY X")
        codes = {i.code for i in cm.check_supported(self.read(rows))}
        self.assertIn("POLYMER_CHAIN_ID_DIVERGES", codes)

    def test_link_kind_and_symmetry(self):
        extra = """loop_
_struct_conn.id
_struct_conn.conn_type_id
_struct_conn.ptnr1_label_asym_id
_struct_conn.ptnr1_label_comp_id
_struct_conn.ptnr1_label_seq_id
_struct_conn.ptnr1_label_atom_id
_struct_conn.ptnr1_auth_asym_id
_struct_conn.ptnr1_auth_comp_id
_struct_conn.ptnr1_auth_seq_id
_struct_conn.ptnr1_symmetry
_struct_conn.ptnr2_label_asym_id
_struct_conn.ptnr2_label_comp_id
_struct_conn.ptnr2_label_seq_id
_struct_conn.ptnr2_label_atom_id
_struct_conn.ptnr2_auth_asym_id
_struct_conn.ptnr2_auth_comp_id
_struct_conn.ptnr2_auth_seq_id
_struct_conn.ptnr2_symmetry
metalc1 metalc A GLY 1 N A GLY 445 4_555 B ZN . ZN A ZN 1000 1_555
"""
        m = self.read(extra=extra)
        self.assertEqual(m.links[0].kind, "metal_coordination")
        codes = {i.code for i in cm.check_supported(m)}
        self.assertTrue({"LINK_METAL", "LINK_SYMMETRY"} <= codes)
        self.assertNotIn("LINK_UNRESOLVED", codes)


class MappingStubTests(unittest.TestCase):
    def meta(self):
        import tempfile
        with tempfile.TemporaryDirectory() as d:
            return cm.read_cif_metadata(write(d, HEADER + ROWS))

    @staticmethod
    def ob(idx, z, res, name, x, chain="A", num=1):
        return cm.ObAtomView(idx, z, res, name, chain, num, (x, 0.0, 0.0))

    def views(self, zn_z=30, ca_z=20):
        return [self.ob(1, 7, "GLY", "N", 0.0), self.ob(2, 6, "GLY", "CA", 1.0),
                self.ob(3, zn_z, "ZN", "ZN", 5.0, "B", 0),
                self.ob(4, ca_z, "CA", "CA", 9.0, "C", 0)]

    def test_clean_row_order_match_and_basis(self):
        r = cm.map_to_openbabel(self.meta(), self.views())
        self.assertTrue(r.used_row_order)
        self.assertEqual(r.matched, {0: 1, 1: 2, 2: 3, 3: 4})
        self.assertFalse([i for i in r.issues if i.severity == "error"])
        # Stub ions sit in chains B and C (label), like Open Babel.
        self.assertEqual(r.ob_identifier_basis["chain"],
                         {"auth+label": 2, "label": 2})

    def test_basis_mirrors_observed_openbabel_behaviour(self):
        v = [self.ob(1, 7, "GLY", "N", 0.0), self.ob(2, 6, "GLY", "CA", 1.0),
             self.ob(3, 30, "ZN", "ZN", 5.0, "B", 0),
             self.ob(4, 20, "CA", "CA", 9.0, "C", 0)]
        r = cm.map_to_openbabel(self.meta(), v)
        self.assertEqual(r.ob_identifier_basis["chain"],
                         {"auth+label": 2, "label": 2})
        self.assertEqual(r.ob_identifier_basis["resnum"],
                         {"label": 2, "neither": 2})

    def test_merged_waters_are_a_warning(self):
        import tempfile
        waters = (
            "HETATM 5 O O . HOH D . ? 10.000 0.000 0.000 2001 HOH A O 1\n"
            "HETATM 6 O O . HOH D . ? 12.000 0.000 0.000 2002 HOH A O 1\n")
        with tempfile.TemporaryDirectory() as d:
            meta = cm.read_cif_metadata(write(d, HEADER + ROWS + waters))
        v = self.views() + [self.ob(5, 8, "HOH", "O", 10.0, "D", 0),
                            self.ob(6, 8, "HOH", "O", 12.0, "D", 0)]
        r = cm.map_to_openbabel(meta, v)
        merges = [i for i in r.issues
                  if i.code == "OB_RESIDUE_MERGES_CIF_RESIDUES"]
        self.assertEqual(len(merges), 1)
        self.assertEqual(merges[0].severity, "warning")
        self.assertEqual(merges[0].ref, ("D", 0))

    def test_merged_non_water_residues_are_an_error(self):
        v = self.views()
        v[3] = self.ob(4, 20, "CA", "CA", 9.0, "B", 0)  # same (B, 0) as ZN
        r = cm.map_to_openbabel(self.meta(), v)
        merges = [i for i in r.issues
                  if i.code == "OB_RESIDUE_MERGES_CIF_RESIDUES"]
        self.assertEqual([(m.severity, m.ref) for m in merges],
                         [("error", ("B", 0))])

    def test_residue_name_mismatch_in_merged_residue_is_reported(self):
        import tempfile
        glycan = (
            "HETATM 5 C C1 . NAG D . ? 10.000 0.000 0.000 600 NAG A C1 1\n"
            "HETATM 6 C C1 . BMA D . ? 12.000 0.000 0.000 601 BMA A C1 1\n")
        with tempfile.TemporaryDirectory() as d:
            meta = cm.read_cif_metadata(write(d, HEADER + ROWS + glycan))
        v = self.views() + [self.ob(5, 6, "NAG", "C1", 10.0, "D", 0),
                            self.ob(6, 6, "NAG", "C1", 12.0, "D", 0)]
        r = cm.map_to_openbabel(meta, v)
        found = [i for i in r.issues
                 if i.code == "OB_RESIDUE_NAME_MISMATCH"]
        self.assertEqual([(i.severity, i.ref) for i in found],
                         [("error", ("D", 0))])
        self.assertIn("BMA", found[0].message)

    def test_zero_atomic_number_is_reported(self):
        r = cm.map_to_openbabel(self.meta(), self.views(zn_z=0, ca_z=0))
        bad = [i for i in r.issues if i.code == "OB_ELEMENT_UNRECOGNIZED"]
        self.assertEqual(len(bad), 2)

    def test_reordered_input_falls_back_to_content_match(self):
        r = cm.map_to_openbabel(self.meta(), list(reversed(self.views())))
        self.assertFalse(r.used_row_order)
        self.assertEqual(len(r.matched), 4)

    def test_duplicate_ob_atoms_are_ambiguous_not_guessed(self):
        v = self.views() + [self.ob(5, 6, "GLY", "CA", 1.0)]
        r = cm.map_to_openbabel(self.meta(), v)
        self.assertIn(1, r.ambiguous)
        self.assertNotIn(1, r.matched)

    def test_extra_ob_atom_is_reported(self):
        v = self.views() + [self.ob(5, 1, "GLY", "H", 7.0)]
        r = cm.map_to_openbabel(self.meta(), v)
        self.assertEqual(r.unmatched_ob, (5,))


def fixture(name):
    p = CIF_DIR / name
    return unittest.skipUnless(p.is_file(), f"missing fixture {p}")


class FixtureTests(unittest.TestCase):
    @fixture("1J2X.cif")
    def test_1j2x_metadata(self):
        m = cm.read_cif_metadata(CIF_DIR / "1J2X.cif")
        self.assertEqual((len(m.atoms), m.models, len(m.links)), (774, (1,), 5))
        self.assertTrue(all(l.kind == "metal_coordination" for l in m.links))
        issues = cm.check_supported(m)
        self.assertEqual(sum(i.code == "LINK_SYMMETRY" for i in issues), 2)
        codes = {i.code for i in issues}
        self.assertIn("POLYMER_NUMBERING_DIVERGES", codes)
        self.assertIn("HETERO_CHAIN_ID_DIVERGES", codes)
        self.assertNotIn("POLYMER_CHAIN_ID_DIVERGES", codes)
        self.assertFalse([i for i in issues if i.severity == "error"])
        zn = [a for a in m.atoms if a.label_comp == "ZN"]
        self.assertEqual((len(zn), zn[0].atomic_num, zn[0].auth_asym,
                          zn[0].label_asym), (1, 30, "A", "E"))
        gly = m.atoms[0]
        self.assertEqual((gly.label_seq, gly.auth_seq), (1, 445))

    @fixture("1C7K.cif")
    def test_1c7k_metadata(self):
        m = cm.read_cif_metadata(CIF_DIR / "1C7K.cif")
        self.assertEqual((len(m.atoms), len(m.links)), (1133, 14))
        self.assertEqual([l.kind for l in m.links].count("covalent"), 1)
        issues = cm.check_supported(m)
        self.assertEqual(sum(i.code == "LINK_SYMMETRY" for i in issues), 1)
        codes = {i.code for i in issues}
        self.assertNotIn("POLYMER_NUMBERING_DIVERGES", codes)
        self.assertIn("HETERO_CHAIN_ID_DIVERGES", codes)
        self.assertFalse([i for i in issues if i.severity == "error"])
        z = {a.label_comp: a.atomic_num for a in m.atoms
             if a.label_comp in ("ZN", "CA") and a.label_atom == a.label_comp}
        self.assertEqual(z, {"ZN": 30, "CA": 20})

    @fixture("1COS.cif")
    def test_1cos_metadata(self):
        m = cm.read_cif_metadata(CIF_DIR / "1COS.cif")
        self.assertEqual((len(m.atoms), m.models, len(m.links)),
                         (741, (1,), 6))
        issues = cm.check_supported(m)
        codes = {i.code for i in issues}
        self.assertFalse([i for i in issues if i.severity == "error"])
        # ACE/NH2 caps are the non-standard partners of the six covale links.
        self.assertEqual(
            sum(i.code == "LINK_COVALENT_LIGAND" for i in issues), 6)
        self.assertIn("POLYMER_NUMBERING_DIVERGES", codes)  # ACE 1 vs 0
        self.assertIn("HETERO_CHAIN_ID_DIVERGES", codes)    # waters D-F vs A-C
        self.assertNotIn("POLYMER_CHAIN_ID_DIVERGES", codes)

    def _validate(self, name, chains=()):
        from openbabel import pybel
        if "mcif" not in pybel.informats:
            self.skipTest("mcif unavailable")
        path = CIF_DIR / name
        if not path.is_file():
            self.skipTest("fixture missing")
        mol = next(pybel.readfile("mcif", str(path)))
        return cm.validate_direct_cif(path, mol.OBMol, chains)

    def test_validate_refuses_openbabel_atomic_number_zero(self):
        for name in ("1C7K.cif", "1J2X.cif"):
            with self.subTest(name):
                with self.assertRaises(cm.UnsupportedCifError) as ctx:
                    self._validate(name)
                self.assertIn("OB_ELEMENT_UNRECOGNIZED",
                              {i.code for i in ctx.exception.issues})

    def test_validate_accepts_1cos_with_consistent_chains(self):
        _, issues = self._validate("1COS.cif", ["A", "B", "C"])
        self.assertFalse([i for i in issues if i.severity == "error"])

    @fixture("1J2X.cif")
    def test_1j2x_short_names_only_info(self):
        m = cm.read_cif_metadata(CIF_DIR / "1J2X.cif")
        sev = {i.severity for i in cm.check_supported(m)
               if i.code == "OB_RESIDUE_NAME_UNRECOGNIZED"}
        self.assertEqual(sev, {"info"})  # ZN

    @fixture("1COS.cif")
    def test_1cos_has_no_short_names(self):
        m = cm.read_cif_metadata(CIF_DIR / "1COS.cif")
        codes = {i.code for i in cm.check_supported(m)}
        self.assertNotIn("OB_RESIDUE_NAME_UNRECOGNIZED", codes)

    @fixture("1COS.cif")
    def test_precheck_accepts_1cos(self):
        meta = cm.precheck_cif(CIF_DIR / "1COS.cif")
        self.assertEqual(len(meta.atoms), 741)

    @fixture("4YN3.cif")
    def test_precheck_refuses_4yn3_before_openbabel(self):
        with self.assertRaises(cm.UnsupportedCifError) as ctx:
            cm.precheck_cif(CIF_DIR / "4YN3.cif")
        self.assertIn("ALTLOC_PRESENT",
                      {i.code for i in ctx.exception.issues})

    def _ob_mapping(self, name):
        from openbabel import pybel
        if "mcif" not in pybel.informats:
            self.skipTest("mcif unavailable")
        path = CIF_DIR / name
        if not path.is_file():
            self.skipTest("fixture missing")
        mol = next(pybel.readfile("mcif", str(path)))
        meta = cm.read_cif_metadata(path)
        return cm.map_to_openbabel(meta, cm.extract_ob_atoms(mol.OBMol))

    def test_1j2x_openbabel_water_merge_documented(self):
        """Documents Open Babel 3.1.1: hetero residues get resnum 0."""
        r = self._ob_mapping("1J2X.cif")
        merges = [i for i in r.issues
                  if i.code == "OB_RESIDUE_MERGES_CIF_RESIDUES"]
        self.assertEqual(sorted(i.ref for i in merges), [("F", 0), ("G", 0)])
        self.assertTrue(all(i.severity == "warning" for i in merges))

    def test_openbabel_chain_letters_follow_first_appearance(self):
        """Documents Open Babel 3.1.1: chain = ordinal of label_asym_id."""
        for name in ("1J2X.cif", "1C7K.cif", "1COS.cif"):
            with self.subTest(name):
                r = self._ob_mapping(name)
                self.assertFalse([i for i in r.issues
                                  if i.code == "OB_CHAIN_UNEXPECTED"])

    def test_1c7k_openbabel_zero_elements_documented(self):
        """Documents Open Babel 3.1.1 behaviour you observed; update on change."""
        r = self._ob_mapping("1C7K.cif")
        bad = {i.ref.label_comp for i in r.issues if i.code == "OB_ELEMENT_UNRECOGNIZED"}
        self.assertEqual(bad, {"ZN", "CA"})
        self.assertFalse([i for i in r.issues
                          if i.code in ("ATOM_UNMATCHED", "ATOM_AMBIGUOUS")])

    def test_1j2x_openbabel_zero_element_documented(self):
        r = self._ob_mapping("1J2X.cif")
        bad = {i.ref.label_comp for i in r.issues if i.code == "OB_ELEMENT_UNRECOGNIZED"}
        self.assertEqual(bad, {"ZN"})


if __name__ == "__main__":
    unittest.main()

