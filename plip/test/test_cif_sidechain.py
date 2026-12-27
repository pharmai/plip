import unittest
from openbabel import pybel
from plip.basic.supplemental import is_sidechain_atom


def residue_with(name, atom_names):
    mol = pybel.ob.OBMol()
    res = mol.NewResidue()
    res.SetName(name)
    atoms = []
    for i, an in enumerate(atom_names):
        a = mol.NewAtom()
        a.SetAtomicNum(6)
        a.SetVector(float(i), 0.0, 0.0)
        res.AddAtom(a)
        res.SetAtomID(a, f" {an:<3s}")
        atoms.append(a)
    return mol, res, atoms


class SidechainTest(unittest.TestCase):
    def test_backbone_and_sidechain_names(self):
        _, res, atoms = residue_with("SER", ["N", "CA", "C", "O", "CB", "OG"])
        flags = [is_sidechain_atom(res, a, True) for a in atoms]
        self.assertEqual(flags, [False, False, False, False, True, True])

    def test_non_amino_residue_is_not_sidechain(self):
        _, res, atoms = residue_with("HOH", ["O"])
        self.assertFalse(is_sidechain_atom(res, atoms[0], True))


if __name__ == "__main__":
    unittest.main()
