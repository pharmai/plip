"""Tests for the direct-mmCIF author chain relabelling helpers."""
import unittest
from types import SimpleNamespace

from openbabel import pybel

from plip.structure.preparation import _apply_author_chains, _author_chain_map


def make_mol(chains):
    """OBMol with one single-atom residue per entry of `chains`."""
    mol = pybel.ob.OBMol()
    for number, chain in enumerate(chains, 1):
        residue = mol.NewResidue()
        residue.SetName("ALA")
        residue.SetChain(chain)
        residue.SetNum(number)
        atom = mol.NewAtom()
        atom.SetAtomicNum(6)
        atom.SetVector(float(number), 0.0, 0.0)
        residue.AddAtom(atom)
    return mol


def meta_for(label_asyms):
    """Stub of CifMetadata: expected_ob_chains only reads atoms[].label_asym."""
    return SimpleNamespace(
        atoms=[SimpleNamespace(label_asym=a) for a in label_asyms])


def chains_of(mol):
    return [r.GetChain() for r in pybel.ob.OBResidueIter(mol)]


class AuthorChainMapTest(unittest.TestCase):
    def test_ordinals_become_author_letters(self):
        # author chains B, C appear first -> Open Babel letters A, B
        mol = make_mol(["A", "B"])
        mapping = _author_chain_map(
            mol, meta_for(["B", "C"]), {"B": "A", "C": "B"})
        self.assertEqual(mapping, {"A": "B", "B": "C"})
        _apply_author_chains(mol, mapping)
        self.assertEqual(chains_of(mol), ["B", "C"])

    def test_swapped_letters_do_not_collide(self):
        # author B appears before author A -> B=ordinal A, A=ordinal B
        mol = make_mol(["A", "B", "A"])
        mapping = _author_chain_map(
            mol, meta_for(["B", "A"]), {"B": "A", "A": "B"})
        self.assertEqual(mapping, {"A": "B", "B": "A"})
        _apply_author_chains(mol, mapping)
        self.assertEqual(chains_of(mol), ["B", "A", "B"])

    def test_identity_map_changes_nothing(self):
        mol = make_mol(["A", "B"])
        mapping = _author_chain_map(
            mol, meta_for(["A", "B"]), {"A": "A", "B": "B"})
        _apply_author_chains(mol, mapping)
        self.assertEqual(chains_of(mol), ["A", "B"])

    def test_refuses_map_that_disagrees_with_first_appearance(self):
        mol = make_mol(["A", "B"])
        with self.assertRaisesRegex(ValueError, "disagrees"):
            _author_chain_map(mol, meta_for(["B", "C"]), {"B": "B", "C": "A"})

    def test_refuses_multicharacter_author_chain(self):
        mol = make_mol(["A"])
        with self.assertRaisesRegex(ValueError, "single alphanumeric"):
            _author_chain_map(mol, meta_for(["AA"]), {"AA": "A"})

    def test_refuses_non_alphanumeric_author_chain(self):
        mol = make_mol(["A"])
        with self.assertRaisesRegex(ValueError, "single alphanumeric"):
            _author_chain_map(mol, meta_for(["-"]), {"-": "A"})

    def test_refuses_open_babel_chain_missing_from_map(self):
        mol = make_mol(["A", "C"])
        with self.assertRaisesRegex(ValueError, "not in the normalization map"):
            _author_chain_map(
                mol, meta_for(["B", "C"]), {"B": "A", "C": "B"})


if __name__ == "__main__":
    unittest.main()

