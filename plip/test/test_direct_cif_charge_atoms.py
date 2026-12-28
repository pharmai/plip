"""Tests for direct-mmCIF standard-residue charge atom selection."""

import unittest
from unittest.mock import Mock

from plip.structure.preparation import _is_charge_sidechain_atom


class DirectCifChargeAtomTests(unittest.TestCase):
    def test_standard_residue_atom_names(self):
        cases = {
            "ARG": ({"NE", "NH1", "NH2"}, {"N", "CA", "CZ"}),
            "HIS": ({"ND1", "NE2"}, {"N", "CA", "CD2"}),
            "LYS": ({"NZ"}, {"N", "CA", "CE"}),
            "ASP": ({"OD1", "OD2"}, {"N", "O", "OXT", "CG"}),
            "GLU": ({"OE1", "OE2"}, {"N", "O", "OXT", "CD"}),
        }

        for residue_name, (included, excluded) in cases.items():
            residue = Mock()
            residue.GetName.return_value = residue_name
            atom = object()

            for name in included | excluded:
                with self.subTest(residue=residue_name, atom=name):
                    # Open Babel atom IDs can contain padding.
                    residue.GetAtomID.return_value = f" {name} "
                    self.assertEqual(
                        _is_charge_sidechain_atom(residue, atom, True),
                        name in included,
                    )

    def test_unknown_residue_and_missing_atom_name_are_not_selected(self):
        residue = Mock()
        atom = object()

        residue.GetName.return_value = "UNK"
        residue.GetAtomID.return_value = "NZ"
        self.assertFalse(_is_charge_sidechain_atom(residue, atom, True))

        residue.GetName.return_value = "LYS"
        residue.GetAtomID.return_value = " "
        self.assertFalse(_is_charge_sidechain_atom(residue, atom, True))

    def test_pdb_keeps_openbabel_property_selection(self):
        residue = Mock()
        atom = object()

        for value in (False, True):
            with self.subTest(property_8=value):
                residue.GetAtomProperty.return_value = value
                self.assertEqual(
                    _is_charge_sidechain_atom(residue, atom, False),
                    value,
                )
                residue.GetAtomProperty.assert_called_with(atom, 8)


if __name__ == "__main__":
    unittest.main()
