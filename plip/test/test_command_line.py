"""
Protein-Ligand Interaction Profiler - Analyze and visualize protein-ligand interactions in PDB files.
test_command_line.py - Unit Tests for special cases.
"""
import os
import subprocess
import sys
import tempfile
import unittest

HERE = os.path.dirname(os.path.abspath(__file__))


def _pdb(name: str) -> str:
    """Absolute path to a file in the test PDB directory."""
    return os.path.join(HERE, 'pdb', name)


def _special(name: str) -> str:
    """Absolute path to a file in the special-case directory."""
    return os.path.join(HERE, 'special', name)


class CommandLineTest(unittest.TestCase):
    """Checks special and extreme cases for input files."""

    def setUp(self) -> None:
        self.tmp_dir = tempfile.TemporaryDirectory()

    def tearDown(self) -> None:
        self.tmp_dir.cleanup()

    def run_plip(self, *args: str) -> int:
        """Run PLIP as an installed module inside the temp directory.

        The working directory is the temp directory, so files PLIP writes
        relative to it (e.g. the protonated PDB with the default -o ./)
        never end up in the source tree.
        """
        return subprocess.call(
            [sys.executable, '-m', 'plip.plipcmd', *args],
            cwd=self.tmp_dir.name,
        )

    def test_empty_input_file(self) -> None:
        """Input file is empty."""
        exitcode = self.run_plip('-f', _special('empty.pdb'), '-o', self.tmp_dir.name)
        self.assertEqual(exitcode, 1)

    def test_invalid_pdb_id(self) -> None:
        """A PDB ID with no valid PDB record is provided."""
        exitcode = self.run_plip('-i', 'xx1x', '-o', self.tmp_dir.name)
        self.assertEqual(exitcode, 1)

    def test_invalid_input_file(self) -> None:
        """A file is provided which is not a PDB file."""
        exitcode = self.run_plip('-f', _special('non-pdb.pdb'), '-o', self.tmp_dir.name)
        self.assertEqual(exitcode, 1)

    def test_pdb_format_not_available(self) -> None:
        """A valid PDB ID is provided, but there is no entry in PDB format from wwPDB."""
        exitcode = self.run_plip('-i', '4v59', '-o', self.tmp_dir.name)
        self.assertEqual(exitcode, 1)

    def test_pdb_format_available(self) -> None:
        """A valid PDB ID is provided and an entry in PDB format is available from wwPDB."""
        exitcode = self.run_plip('-i', '1acj', '-o', self.tmp_dir.name)
        self.assertEqual(exitcode, 0)

    def test_valid_pdb(self) -> None:
        """A valid PDB file is analyzed and the XML report and protonated PDB are written."""
        exitcode = self.run_plip('-x', '-f', _pdb('1eve.pdb'), '-o', self.tmp_dir.name)
        self.assertEqual(exitcode, 0)
        self.assertEqual(len(os.listdir(self.tmp_dir.name)), 2)

    def test_stdout(self) -> None:
        """The report goes to stdout; the protonated PDB goes to the working directory (-o default)."""
        stale = os.path.join(HERE, '1eve_protonated.pdb')
        mtime_before = os.path.getmtime(stale) if os.path.exists(stale) else None
    
        exitcode = self.run_plip('-t', '-f', _pdb('1eve.pdb'), '-O')
        self.assertEqual(exitcode, 0)
    
        # Established behavior: the protonated file goes to the working directory (the temp dir).
        self.assertTrue(os.path.exists(os.path.join(self.tmp_dir.name, '1eve_protonated.pdb')))
    
        # The test directory must not be written to (ignores a pre-existing stale file).
        mtime_after = os.path.getmtime(stale) if os.path.exists(stale) else None
        self.assertEqual(mtime_before, mtime_after)

    def test_help(self) -> None:
        """The help text is printed and the program exits successfully."""
        exitcode = self.run_plip('-h')
        self.assertEqual(exitcode, 0)


if __name__ == '__main__':
    unittest.main()

