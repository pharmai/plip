"""_drop_coordinate_less_atoms removes atoms without state-1 coordinates."""
import unittest

try:
    import pymol
    pymol.finish_launching(["pymol", "-qc"])
    from pymol import cmd
    from plip.visualization.visualize import _drop_coordinate_less_atoms
    HAVE_PYMOL = True
except Exception:  # PyMOL, Open Babel or plip imports unavailable
    HAVE_PYMOL = False

OBJ = "obj"


def build(extra_name=None):
    """Three atoms in state 1, plus optionally one atom in state 2 only."""
    cmd.reinitialize()
    for i, name in enumerate(("N", "CA", "C"), start=1):
        cmd.pseudoatom(OBJ, name=name, resn="GLY", resi=str(i), chain="A",
                       elem="C", pos=[float(i), 0.0, 0.0], state=1)
    if extra_name is not None:
        cmd.pseudoatom(OBJ, name=extra_name, resn="GLY", resi="9", chain="A",
                       elem="C", pos=[9.0, 9.0, 9.0], state=2)


def indices(selection=OBJ):
    found = []
    cmd.iterate(selection, "found.append(index)", space={"found": found})
    return found


def visible_indices():
    found = []
    cmd.iterate_state(1, OBJ, "found.append(index)", space={"found": found})
    return found


@unittest.skipUnless(HAVE_PYMOL, "PyMOL is not available")
class TestDropCoordinateLessAtoms(unittest.TestCase):
    def test_precondition_extra_atom_is_invisible_in_state_1(self):
        build("CA")
        self.assertEqual(cmd.count_atoms(OBJ), 4)
        self.assertEqual(len(visible_indices()), 3)

    def test_nothing_to_remove(self):
        build()
        _drop_coordinate_less_atoms(OBJ)
        self.assertEqual(cmd.count_atoms(OBJ), 3)
        self.assertEqual(sorted(indices()), sorted(visible_indices()))

    def test_extra_ca_atom_is_removed(self):
        build("CA")
        _drop_coordinate_less_atoms(OBJ)
        self.assertEqual(cmd.count_atoms(OBJ), 3)
        # every remaining atom has state-1 coordinates, so cmd.alter and
        # the index mapping see the same set of atoms
        self.assertEqual(sorted(indices()), sorted(visible_indices()))

    def test_extra_non_ca_atom_is_refused(self):
        build("OXT")
        with self.assertRaises(ValueError) as ctx:
            _drop_coordinate_less_atoms(OBJ)
        self.assertIn("non-CA", str(ctx.exception))
        self.assertEqual(cmd.count_atoms(OBJ), 4)   # nothing was removed


if __name__ == "__main__":
    unittest.main()
