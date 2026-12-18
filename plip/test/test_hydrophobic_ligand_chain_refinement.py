"""Regression tests for ligand-side hydrophobic refinement."""

import unittest
from types import SimpleNamespace
from unittest.mock import patch

from plip.basic import config
from plip.structure.preparation import PLInteraction


def contact(ligand_atom, ligand_chain, distance):
    return SimpleNamespace(
        bsatom=SimpleNamespace(idx=101),
        ligatom=SimpleNamespace(idx=ligand_atom),
        resnr=42,
        reschain="A",
        resnr_l=5,
        reschain_l=ligand_chain,
        distance=distance,
    )


class HydrophobicLigandChainRefinementTests(unittest.TestCase):
    def refine(self, contacts):
        with patch.multiple(
            config,
            PEPTIDES=[],
            INTRA=None,
            CHAINS=[["A"], ["B", "D"]],
            REGIONS=None,
        ):
            return PLInteraction.refine_hydrophobic(contacts, [])

    def test_same_residue_number_in_different_ligand_chains(self):
        result = self.refine([
            contact(1, "B", 3.0),
            contact(2, "D", 3.5),
        ])

        self.assertEqual(
            {(item.reschain_l, item.ligatom.idx) for item in result},
            {("B", 1), ("D", 2)},
        )

    def test_same_ligand_residue_keeps_closest_contact(self):
        result = self.refine([
            contact(1, "B", 3.5),
            contact(2, "B", 3.0),
        ])

        self.assertEqual(len(result), 1)
        self.assertEqual(result[0].ligatom.idx, 2)


if __name__ == "__main__":
    unittest.main()
