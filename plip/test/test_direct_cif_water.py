"""Regression test for grouped water residues in direct mmCIF input."""

import re
import shutil
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

from openbabel import pybel

from plip.basic import config
from plip.basic.supplemental import euclidean3d
from plip.structure.preparation import Ligand, PDBComplex

# 4YN3 (altlocs + glycan) is refused by the direct-CIF validator, so use
# 1J2X: 52 waters share one Open Babel residue next to peptide chain B.
FIXTURE = Path(__file__).resolve().parent / "cif" / "1J2X.cif"

def write_case_fixed_copy(src, dst):
    """TEST ONLY: rewrite the HETATM type_symbol ZN -> Zn.

    Open Babel 3.1.1's mcif reader looks elements up case-sensitively, so
    uppercase ZN gets atomic number 0 and plip.structure.cif_metadata
    refuses the file. This is not a production workaround.
    """
    out = []
    for line in Path(src).read_text(encoding="utf-8").splitlines(keepends=True):
        if line.startswith("HETATM"):
            line = re.sub(r"^(HETATM\s+\d+\s+)ZN\b", r"\1Zn", line)
        out.append(line)
    Path(dst).write_text("".join(out), encoding="utf-8")


class TestDirectCifWater(unittest.TestCase):
    def test_all_nearby_grouped_water_oxygens_are_selected(self):
        cif = FIXTURE
        self.assertTrue(cif.is_file(), f"Fixture not found: {cif}")

        with patch.multiple(
            config,
            MODEL=1,
            PEPTIDES=["B"],
            INTRA=None,
            CHAINS=None,
            REGIONS=None,
            ALTLOC=False,
            DNARECEPTOR=False,
            KEEPMOD=False,
            NOHYDRO=False,
            NOPDBCANMAP=True,
        ):
            tmp = tempfile.mkdtemp()
            self.addCleanup(shutil.rmtree, tmp, True)
            fixed = Path(tmp) / "1J2X_case_fixed.cif"
            write_case_fixed_copy(cif, fixed)
            complex_ = PDBComplex()
            complex_.load_mmcif_openbabel(str(fixed))

            self.assertEqual(len(complex_.ligands), 1)
            raw_ligand = complex_.ligands[0]
            ligand = Ligand(complex_, raw_ligand)

            expected = set()
            grouped_nearby = []

            for residue in raw_ligand.water:
                nearby = []
                for atom in pybel.ob.OBResidueAtomIter(residue):
                    if atom.GetAtomicNum() != 8 or atom.GetIdx() in complex_.altconf:
                        continue

                    oxygen = pybel.Atom(atom)
                    if euclidean3d(ligand.centroid, oxygen.coords) < (
                        ligand.max_dist_to_center + config.BS_DIST
                    ):
                        idx = complex_.Mapper.mapid(atom.GetIdx(), mtype="protein")
                        expected.add(idx)
                        nearby.append(idx)

                if len(nearby) > 1:
                    grouped_nearby.append(nearby)

            self.assertTrue(
                grouped_nearby,
                "Fixture did not produce a grouped residue with multiple nearby waters",
            )

            selected = [water.oxy_orig_idx for water in ligand.water]
            self.assertEqual(len(selected), len(set(selected)), "Duplicate water IDs")
            self.assertEqual(set(selected), expected)

            selected_coords = {
                tuple(round(value, 3) for value in water.oxy.coords)
                for water in ligand.water
            }
            # Several distinct oxygens from the merged water residue.
            self.assertGreater(len(selected_coords), 1)



if __name__ == "__main__":
    unittest.main()
