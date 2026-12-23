"""Focused tests for direct-mmCIF chain selection."""

import unittest
from types import SimpleNamespace
from unittest.mock import Mock, patch

from plip.basic import config
from plip.structure import preparation


def residue(chain, amino=True, water=False):
    res = Mock()
    res.GetChain.return_value = chain
    res.GetResidueProperty.side_effect = lambda prop: {
        0: amino,
        9: water,
    }.get(prop, False)
    return res


class DirectCifChainValidationTests(unittest.TestCase):
    def setUp(self):
        self.receptor = residue("A")
        self.ligand = residue("B")
        self.excluded = residue("C")
        self.residues = [self.receptor, self.ligand, self.excluded]

        atom = Mock()
        atom.GetAtomicNum.return_value = 6
        self.heavy_atom = atom

    def validate(self, chains):
        with (
            patch.object(
                preparation.pybel.ob,
                "OBResidueIter",
                return_value=iter(self.residues),
            ),
            patch.object(
                preparation.pybel.ob,
                "OBResidueAtomIter",
                side_effect=lambda res: iter([self.heavy_atom]),
            ),
            patch.object(
                preparation.LigandFinder,
                "is_het_residue",
                return_value=False,
            ),
        ):
            preparation._validate_mmcif_chains(object(), chains)

    def test_valid_chain_pair(self):
        self.validate([["A"], ["B"]])

    def test_invalid_groups(self):
        cases = [
            None,
            [],
            [["A"]],
            [[], ["B"]],
            [["A"], []],
            [["A"], [""]],
            [["A"], [" B "]],
        ]
        for chains in cases:
            with self.subTest(chains=chains):
                with self.assertRaisesRegex(ValueError, "non-empty"):
                    self.validate(chains)

    def test_duplicate_and_overlapping_chains(self):
        with self.assertRaisesRegex(ValueError, "duplicate"):
            self.validate([["A", "A"], ["B"]])
        with self.assertRaisesRegex(ValueError, "overlap"):
            self.validate([["A"], ["A"]])

    def test_missing_receptor_or_ligand(self):
        for chains in ([["Z"], ["B"]], [["A"], ["Z"]]):
            with self.subTest(chains=chains):
                with self.assertRaisesRegex(ValueError, "eligible Open Babel"):
                    self.validate(chains)

    def test_non_amino_receptor_and_hetero_ligand_are_rejected(self):
        self.receptor.GetResidueProperty.side_effect = lambda prop: False
        with self.assertRaisesRegex(ValueError, "eligible Open Babel"):
            self.validate([["A"], ["B"]])

        self.receptor = residue("A")
        self.residues[0] = self.receptor
        with (
            patch.object(
                preparation.pybel.ob,
                "OBResidueIter",
                return_value=iter(self.residues),
            ),
            patch.object(
                preparation.pybel.ob,
                "OBResidueAtomIter",
                side_effect=lambda res: iter([self.heavy_atom]),
            ),
            patch.object(
                preparation.LigandFinder,
                "is_het_residue",
                side_effect=lambda res: res is self.ligand,
            ),
        ):
            with self.assertRaisesRegex(ValueError, "eligible Open Babel"):
                preparation._validate_mmcif_chains(
                    object(), [["A"], ["B"]]
                )

    def test_metal_candidates_exclude_other_chains(self):
        atoms = {}
        for index, res in enumerate(self.residues, start=1):
            res.GetName.return_value = "ASP"
            res.GetAtomID.return_value = "OD1"
            res.GetNum.return_value = index
            res.GetAtomProperty.return_value = True

            atom = Mock()
            atom.GetType.return_value = "O"
            atom.GetIdx.return_value = index
            atoms[res.GetChain()] = atom

        site = SimpleNamespace(
            complex=SimpleNamespace(filetype="mcif"),
            regions=None,
            Mapper=SimpleNamespace(mapid=lambda idx, **kwargs: idx),
            mtype="protein",
            bsid=None,
            altconf=[],
        )

        with (
            patch.multiple(config, CHAINS=[["A"], ["B"]], PEPTIDES=[]),
            patch.object(
                preparation.pybel.ob,
                "OBResidueIter",
                return_value=iter(self.residues),
            ),
            patch.object(
                preparation.pybel.ob,
                "OBResidueAtomIter",
                side_effect=lambda res: iter([atoms[res.GetChain()]]),
            ),
            patch.object(preparation.pybel, "Atom", side_effect=lambda a: a),
        ):
            candidates = preparation.BindingSite.find_metal_binding(
                site, SimpleNamespace(OBMol=object())
            )

        self.assertTrue(candidates)
        self.assertEqual({candidate.reschain for candidate in candidates}, {"A"})


if __name__ == "__main__":
    unittest.main()
