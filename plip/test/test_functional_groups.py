import unittest

from openbabel import pybel

from plip.structure.preparation import Mol


def count_carboxylates(smiles: str) -> int:
    mol = pybel.readstring('smi', smiles)
    return sum(1 for atom in mol.atoms if Mol.is_functional_group(atom, 'carboxylate'))


class CarboxylateTest(unittest.TestCase):

    def test_carboxylates(self) -> None:
        """Carboxylates are detected in any protonation state and when bound to a metal"""
        for name, smiles in [('acetate', 'CC(=O)[O-]'), ('acetic acid', 'CC(=O)O'), ('zinc acetate', 'CC(=O)O[Zn]')]:
            with self.subTest(name):
                self.assertEqual(count_carboxylates(smiles), 1)
        self.assertEqual(count_carboxylates('OC(=O)CCC(=O)O'), 2)

    def test_no_carboxylates(self) -> None:
        """Esters and (hemi)acetals have a carbon bound to two oxygens, but no negative charge"""
        for name, smiles in [('methyl acetate', 'CC(=O)OC'), ('gamma-butyrolactone', 'O=C1CCCO1'),
                             ('glucose', 'OCC1OC(O)C(O)C(O)C1O'),
                             ('maltose', 'OCC1OC(OC2C(O)C(O)C(O)OC2CO)C(O)C(O)C1O')]:
            with self.subTest(name):
                self.assertEqual(count_carboxylates(smiles), 0)
