import unittest
from openbabel import pybel
from plip.structure.preparation import _validate_mmcif_intra


def make_mol(items):
    mol = pybel.ob.OBMol()
    for chain, number, name in items:
        residue = mol.NewResidue()
        residue.SetName(name)
        residue.SetChain(chain)
        residue.SetNum(number)
        atom = mol.NewAtom()
        atom.SetAtomicNum(6)
        atom.SetVector(float(number), 0.0, 0.0)
        residue.AddAtom(atom)
    return mol


class IntraValidationTest(unittest.TestCase):
    def setUp(self):
        self.mol = make_mol([("A", 1, "ALA"), ("A", 2, "GLY"), ("B", 6, "HOH")])

    def test_accepts_polymer_chain(self):
        _validate_mmcif_intra(self.mol, "A")

    def test_refuses_unknown_chain(self):
        with self.assertRaisesRegex(ValueError, "'C'"):
            _validate_mmcif_intra(self.mol, "C")

    def test_refuses_water_only_chain(self):
        with self.assertRaisesRegex(ValueError, "'B'"):
            _validate_mmcif_intra(self.mol, "B")


if __name__ == "__main__":
    unittest.main()
