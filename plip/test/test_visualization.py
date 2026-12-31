import os
import pickle
import subprocess
import sys
import tempfile
import unittest

from plip.test.helpers import pdb_path

from plip.basic import config
from plip.basic.remote import VisualizerData
from plip.structure.preparation import PDBComplex
from plip.visualization.visualize import visualize_in_pymol

PDB_FILE = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'pdb', '1vsn.pdb')


class VisualizationTest(unittest.TestCase):

    def setUp(self) -> None:
        self.tmp_dir = tempfile.mkdtemp()

    def test_visualization(self) -> None:

        pdb_file = pdb_path('2ndo.pdb')
        binding_site_id = 'SFQ:A:201'
        config.PYMOL = True
        config.MODEL = 2
        config.OUTPATH = str(self.tmp_dir)
        pdb_complex = PDBComplex()
        pdb_complex.load_pdb(pdb_file)
        for ligand in pdb_complex.ligands:
            if ':'.join([ligand.hetid, ligand.chain, str(ligand.position)]) == binding_site_id:
                pdb_complex.characterize_complex(ligand)
        visualizer_complexes = [VisualizerData(pdb_complex, site) for site in sorted(pdb_complex.interaction_sets) if
                                not len(pdb_complex.interaction_sets[site].interacting_res) == 0]
        visualize_in_pymol(visualizer_complexes[0])
        self.assertEqual(1, len(os.listdir(self.tmp_dir)))

    def test_standard_input_is_left_to_the_caller(self) -> None:
        """PyMOL must not read the standard input, e.g. the file list of a shell loop that calls PLIP."""
        with tempfile.TemporaryFile(buffering=0) as stdin:
            stdin.write(b'next.pdb\n')
            stdin.seek(0)
            result = subprocess.run([sys.executable, '-m', 'plip.plipcmd', '-f', PDB_FILE, '--pymol',
                                     '-o', self.tmp_dir],
                                    stdin=stdin, stdout=subprocess.DEVNULL, stderr=subprocess.PIPE, text=True)
            self.assertEqual(stdin.read(), b'next.pdb\n')
        # Once PyMOL runs, the exit code is 0 even after a traceback
        self.assertEqual(result.returncode, 0, result.stderr)
        self.assertNotIn('Error', result.stderr)
        # A session is a pickled dictionary
        with open(os.path.join(self.tmp_dir, '1VSN_NFT_A_283.pse'), 'rb') as session:
            names = [entry[0] for entry in pickle.load(session)['names'] if entry]
        self.assertIn('Ligand_NFT', names)

    def test_pymol_is_not_told_to_read_standard_input(self) -> None:
        """PLIP can end before PyMOL gets to read anything, so check the PyMOL option as well."""
        # In a new process, because PyMOL keeps the options of its first start
        code = ('import sys, pymol; from plip.plipcmd import main; main(); '
                'print("read_stdin:", pymol.invocation.options.read_stdin, file=sys.stderr)')
        result = subprocess.run([sys.executable, '-c', code, '-f', PDB_FILE, '--pymol', '-o', self.tmp_dir],
                                stdin=subprocess.DEVNULL, stdout=subprocess.DEVNULL, stderr=subprocess.PIPE,
                                text=True)
        self.assertIn('read_stdin: 0', result.stderr)

    def test_default_options_do_not_read_standard_input(self) -> None:
        """Other callers of start_pymol may rely on its default options."""
        # Set what -c would set, so that PyMOL needs no display
        code = ('import sys, pymol; options = pymol.invocation.options; options.no_gui = 1; options.external_gui = 0; '
                'from plip.basic.supplemental import start_pymol; start_pymol(run=True); '
                'print("read_stdin:", options.read_stdin, file=sys.stderr)')
        result = subprocess.run([sys.executable, '-c', code], stdin=subprocess.DEVNULL, stdout=subprocess.DEVNULL,
                                stderr=subprocess.PIPE, text=True)
        self.assertIn('read_stdin: 0', result.stderr)
