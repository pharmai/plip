"""Regression tests for hydrophobic contacts across receptor chains."""

import unittest
from types import SimpleNamespace
from unittest.mock import patch

from plip.basic import config
from plip.structure.preparation import PLInteraction


def contact(protein_atom, receptor_chain, distance):
    return SimpleNamespace(
        bsatom=SimpleNamespace(idx=protein_atom),
        ligatom=SimpleNamespace(idx=1),
        resnr=42,
        reschain=receptor_chain,
        resnr_l=5,
        reschain_l="B",
        distance=distance,
    )


class HydrophobicChainRefinementTests(unittest.TestCase):
    def refine(self, contacts):
        with patch.multiple(
            config,
            PEPTIDES=[],
            INTRA=None,
            CHAINS=[["A", "C"], ["B"]],
            REGIONS=None,
        ):
            return PLInteraction.refine_hydrophobic(contacts, [])

    def test_same_residue_number_in_different_chains(self):
        contacts = [
            contact(101, "A", 3.0),
            contact(102, "C", 3.5),
        ]

        result = self.refine(contacts)

        self.assertEqual(
            {(item.reschain, item.bsatom.idx) for item in result},
            {("A", 101), ("C", 102)},
        )

    def test_same_residue_keeps_closest_contact(self):
        contacts = [
            contact(101, "A", 3.0),
            contact(102, "A", 3.5),
        ]

        result = self.refine(contacts)

        self.assertEqual(len(result), 1)
        self.assertEqual(result[0].bsatom.idx, 101)


if __name__ == "__main__":
    unittest.main()

