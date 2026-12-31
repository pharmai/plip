import unittest

from plip.test.helpers import pdb_path

from plip.structure.preparation import PDBComplex, PLInteraction


def characterize_complex(pdb_file: str, binding_site_id: str) -> PLInteraction:
    pdb_complex = PDBComplex()
    pdb_complex.load_pdb(pdb_file)
    for ligand in pdb_complex.ligands:
        if ':'.join([ligand.hetid, ligand.chain, str(ligand.position)]) == binding_site_id:
            pdb_complex.characterize_complex(ligand)
    return pdb_complex.interaction_sets[binding_site_id]


class PiCationTest(unittest.TestCase):

    def test_1gyx(self) -> None:
        """Both nitrogens of the piperazine ring in EPE interact with TYR72"""
        interactions = characterize_complex(pdb_path('1gyx.pdb'), 'EPE:B:1077')
        pications = interactions.pication_paro
        self.assertEqual([p.resnr for p in pications], [72, 72])
        self.assertEqual([p.charge.atoms_orig_idx[0] for p in pications], [1313, 1316])
