import unittest

from plip.structure.preparation import _is_metal_mainchain_atom


class FakeResidue:
    """Minimal OBResidue stand-in."""

    def __init__(self, name, atom_names, ob_flag=False):
        self._name, self._atoms, self._flag = name, atom_names, ob_flag

    def GetName(self):
        return self._name

    def GetAtomID(self, atom):
        return self._atoms[atom]      # " O  " style, as Open Babel returns it

    def GetAtomProperty(self, atom, prop):
        assert prop == 2              # main-chain flag
        return self._flag


class MetalMainchainAtomTest(unittest.TestCase):

    def test_direct_cif_accepts_o_of_hetatm_residue(self) -> None:
        """Fumarate carboxylate O/OXT counts, as the PDB route's flag does (5FY4: MN-FUM 2.17 A)."""
        fum = FakeResidue("FUM", {"O": " O  ", "OXT": " OXT", "O7": " O7 ", "C": " C  "})
        self.assertTrue(_is_metal_mainchain_atom(fum, "O", True))
        self.assertTrue(_is_metal_mainchain_atom(fum, "OXT", True))

    def test_direct_cif_rejects_other_atom_names(self) -> None:
        fum = FakeResidue("FUM", {"O7": " O7 ", "C": " C  "})
        self.assertFalse(_is_metal_mainchain_atom(fum, "O7", True))
        self.assertFalse(_is_metal_mainchain_atom(fum, "C", True))

    def test_direct_cif_standard_residue_still_accepted(self) -> None:
        leu = FakeResidue("LEU", {"O": " O  ", "CA": " CA "})
        self.assertTrue(_is_metal_mainchain_atom(leu, "O", True))
        self.assertFalse(_is_metal_mainchain_atom(leu, "CA", True))

    def test_pdb_route_uses_open_babel_flag(self) -> None:
        res = FakeResidue("FUM", {"O": " O  "}, ob_flag=True)
        self.assertTrue(_is_metal_mainchain_atom(res, "O", False))
        res = FakeResidue("LEU", {"O": " O  "}, ob_flag=False)
        self.assertFalse(_is_metal_mainchain_atom(res, "O", False))


if __name__ == "__main__":
    unittest.main()

