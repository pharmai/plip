import unittest
from openbabel import pybel
from plip.structure.preparation import _validate_mmcif_regions


def make_mol(items):
    """items: (chain, number, resname) -> one single-atom residue each."""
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


class RegionValidationTest(unittest.TestCase):
    def setUp(self):
        self.mol = make_mol([("A", 1, "ALA"), ("A", 2, "GLY"),
                             ("B", 5, "SER"), ("B", 6, "HOH")])

    def test_accepts_polymer_residues(self):
        missing = _validate_mmcif_regions(
            self.mol, [({"A": [1, 2]}, {"B": [5]}), ({"B": [5]}, None)])
        self.assertEqual(missing, {})

    def test_partly_missing_numbers_are_reported_not_refused(self):
        missing = _validate_mmcif_regions(self.mol, [({"A": [1, 3, 4]}, None)])
        self.assertEqual(missing, {"ligand A": [3, 4]})

    def test_refuses_chain_without_any_match(self):
        with self.assertRaisesRegex(ValueError, "A:3-4"):
            _validate_mmcif_regions(self.mol, [({"A": [3, 4]}, None)])

    def test_refuses_missing_chain(self):
        with self.assertRaisesRegex(ValueError, "receptor region C:1"):
            _validate_mmcif_regions(self.mol, [({"A": [1]}, {"C": [1]})])

    def test_refuses_water(self):
        with self.assertRaisesRegex(ValueError, "B:6"):
            _validate_mmcif_regions(self.mol, [({"B": [6]}, None)])

if __name__ == "__main__":
    unittest.main()
