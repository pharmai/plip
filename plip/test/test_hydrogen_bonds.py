import unittest

from plip.test.helpers import pdb_path

from plip.basic import config
from plip.structure.preparation import PDBComplex, PLInteraction
from unittest.mock import patch


def characterize_complex(pdb_file: str, binding_site_id: str) -> PLInteraction:
    pdb_complex = PDBComplex()
    pdb_complex.load_pdb(pdb_file)
    for ligand in pdb_complex.ligands:
        if ':'.join([ligand.hetid, ligand.chain, str(ligand.position)]) == binding_site_id:
            pdb_complex.characterize_complex(ligand)
    return pdb_complex.interaction_sets[binding_site_id]


class HydrogenBondTestCase(unittest.TestCase):

    def test_4dst_nondeterministic_protonation(self) -> None:
        config.NOHYDRO = False
        for i in range(0, 10):
            interactions = characterize_complex(pdb_path('4dst.pdb'), 'GCP:A:202')
            all_hbonds = interactions.hbonds_ldon + interactions.hbonds_pdon
            self.assertTrue(len(all_hbonds) == 16 or len(all_hbonds) == 17)

    def test_4dst_deterministic_protonation(self) -> None:
        config.NOHYDRO = True
        for i in range(0, 10):
            interactions = characterize_complex(pdb_path('4dst_protonated.pdb'), 'GCP:A:202')
            all_hbonds = interactions.hbonds_ldon + interactions.hbonds_pdon
            self.assertTrue(len(all_hbonds) == 16)

    def test_no_protonation_uses_existing_hydrogens(self) -> None:
        """NOHYDRO skips adding hydrogens; existing ones remain usable."""
        fixture = pdb_path('1x0n_state_1.pdb')

        # Record coordinates of explicit input hydrogens.
        with open(fixture) as pdb:
            input_h_coords = {
                (float(line[30:38]), float(line[38:46]), float(line[46:54]))
                for line in pdb
                if line.startswith(('ATOM  ', 'HETATM'))
                and line[76:78].strip().upper() == 'H'
            }

        with patch.object(config, 'NOHYDRO', True):
            interactions = characterize_complex(fixture, 'DTF:A:174')

        bonds = interactions.hbonds_ldon
        pairs = {(bond.d_orig_idx, bond.a_orig_idx) for bond in bonds}

        # These two interactions were observed with this fixture and
        # Open Babel 3.1.1. Check endpoints rather than only a total.
        self.assertTrue({(1674, 744), (1676, 781)}.issubset(pairs))

        for bond in bonds:
            coords = tuple(round(value, 3) for value in bond.h.coords)
            self.assertIn(coords, input_h_coords)
