import unittest
from openbabel import pybel
from plip.structure.preparation import _is_nucleic_phosphate_atom


def nucleotide():
    mol = pybel.ob.OBMol()
    res = mol.NewResidue()
    res.SetName("DA")
    atoms = {}
    for i, (name, z) in enumerate((("P", 15), ("OP1", 8), ("C5'", 6))):
        a = mol.NewAtom()
        a.SetAtomicNum(z)
        a.SetVector(float(i), 0.0, 0.0)
        res.AddAtom(a)
        res.SetAtomID(a, f" {name:<3s}")
        atoms[name] = a
    return mol, res, atoms


class PhosphateTest(unittest.TestCase):
    def test_direct_cif_uses_element(self):
        _, res, a = nucleotide()
        self.assertTrue(_is_nucleic_phosphate_atom(res, a["P"], True))
        self.assertFalse(_is_nucleic_phosphate_atom(res, a["OP1"], True))
        self.assertFalse(_is_nucleic_phosphate_atom(res, a["C5'"], True))


if __name__ == "__main__":
    unittest.main()
