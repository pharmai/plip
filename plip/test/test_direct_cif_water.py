"""Regression test for grouped water residues in direct mmCIF input."""

import os
import unittest
from pathlib import Path
from unittest.mock import patch

from openbabel import pybel

from plip.basic import config
from plip.basic.supplemental import euclidean3d
from plip.structure.preparation import Ligand, PDBComplex

FIXTURE = Path(__file__).resolve().parent / "cif" / "4YN3.cif"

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
            complex_ = PDBComplex()
            complex_.load_mmcif_openbabel(str(cif))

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
            self.assertIn((-2.191, 42.048, 15.219), selected_coords)
            self.assertIn((0.133, 31.644, 16.597), selected_coords)



if __name__ == "__main__":
    unittest.main()
