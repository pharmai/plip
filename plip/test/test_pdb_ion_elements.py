"""Ion atoms named NA/OS must not be treated as PDBQT atom types."""
import unittest

from plip.structure.preparation import PDBParser


def hetatm(name, resname, element, serial=1):
    return (f"HETATM{serial:5d} {name:<4s} {resname:>3s} A{301:4d}    "
            f"{-26.289:8.3f}{-34.976:8.3f}{10.642:8.3f}{1.0:6.2f}{14.67:6.2f}"
            f"          {element:>2s}  ")


class TestIonElements(unittest.TestCase):
    def fix(self, line):
        parser = PDBParser.__new__(PDBParser)
        parser.num_fixed_lines = 0
        fixed, _ = parser.fix_pdbline(line, 0)
        return parser, fixed

    def test_sodium_ion_keeps_element(self):
        line = hetatm("NA", "NA", "NA")
        parser, fixed = self.fix(line)
        self.assertEqual(fixed.rstrip("\n"), line)
        self.assertEqual(fixed[76:78], "NA")
        self.assertEqual(parser.num_fixed_lines, 0)

    def test_osmium_ion_keeps_element(self):
        line = hetatm("OS", "OS", "OS")
        _, fixed = self.fix(line)
        self.assertEqual(fixed[76:78], "OS")

    def test_pdbqt_atom_type_is_still_converted(self):
        line = ("ATOM      1  N1  LIG A   1      11.000  12.000  13.000"
                "  1.00  0.00    -0.200 NA")
        parser, fixed = self.fix(line)
        self.assertEqual(fixed.split()[-1], "N")
        self.assertGreater(parser.num_fixed_lines, 0)

    def test_pdbqt_atom_type_in_hetatm_is_still_converted(self):
        line = hetatm("N1", "LIG", "NA")
        _, fixed = self.fix(line)
        self.assertTrue(fixed.rstrip().endswith(" N"))


if __name__ == "__main__":
    unittest.main()
