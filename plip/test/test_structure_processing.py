import unittest

from plip.test.helpers import pdb_path

from plip.basic import config
from plip.basic.supplemental import euclidean3d, whichchain, whichresnumber
from plip.structure.preparation import PDBComplex, PLInteraction


def characterize_complex(pdb_file: str, binding_site_id: str) -> PLInteraction:
    pdb_complex = PDBComplex()
    pdb_complex.load_pdb(pdb_file)
    for ligand in pdb_complex.ligands:
        if ':'.join([ligand.hetid, ligand.chain, str(ligand.position)]) == binding_site_id:
            pdb_complex.characterize_complex(ligand)
    return pdb_complex.interaction_sets[binding_site_id]


class StructureProcessingTestCase(unittest.TestCase):
    def test_nmr(self) -> None:
        all_hydrogen_bonds = set()
        for i in range(1, 10):
            config.MODEL = i
            interactions = characterize_complex(pdb_path('2ndo.pdb'), 'SFQ:A:201')
            all_hbonds = interactions.hbonds_ldon + interactions.hbonds_pdon
            all_hydrogen_bonds.add(len(all_hbonds))
        # models contain from 0-2 hydrogen bonds
        self.assertEqual(all_hydrogen_bonds, {0, 1, 2})

    def test_nmr_invalid_model(self) -> None:
        config.MODEL = 11
        interactions = characterize_complex(pdb_path('2ndo.pdb'), 'SFQ:A:201')
        all_hbonds = interactions.hbonds_ldon + interactions.hbonds_pdon
        self.assertEqual(len(all_hbonds), 1)

    def test_invalid_model_keeps_header_records(self) -> None:
        """The fallback to model 1 still reads LINK and MODRES records."""
        with open(pdb_path('1xdn.pdb')) as f:
            lines = f.readlines()
        first = next(i for i, line in enumerate(lines) if line.startswith(('ATOM', 'HETATM')))
        last = max(i for i, line in enumerate(lines) if line.startswith(('ATOM', 'HETATM', 'TER')))
        pdb = ''.join(lines[:first] + ['MODEL        1\n'] + lines[first:last + 1] + ['ENDMDL\n'] + lines[last + 1:])
        ligands = {}
        try:
            for model in (1, 2):
                config.MODEL = model
                pdb_complex = PDBComplex()
                pdb_complex.load_pdb(pdb, as_string=True)
                ligands[model] = sorted(ligand.longname for ligand in pdb_complex.ligands)
        finally:
            config.MODEL = 1
        self.assertEqual(ligands[1], ['ATP-MG'])
        self.assertEqual(ligands[2], ligands[1])

    def test_binding_site_distances(self) -> None:
        """Compare the binding site with explicitly calculated atom distances."""
        config.MODEL = 1
        interactions = characterize_complex(pdb_path('1osn.pdb'), 'BVP:A:500')
        expected_min_dist = {}
        for atom in interactions.bindingsite.all_atoms:
            distance = min(euclidean3d(atom.coords, lig_atom.coords) for lig_atom in interactions.ligand.all_atoms)
            self.assertLessEqual(distance, config.BS_DIST)
            residue = f'{whichresnumber(atom)}{whichchain(atom)}'
            expected_min_dist[residue] = min(distance, expected_min_dist.get(residue, distance))
        # Residues beyond the cutoff are listed as well, but have no binding site atoms
        min_dist = {residue: distance for residue, (distance, _) in interactions.bindingsite.min_dist.items()
                    if distance <= config.BS_DIST}
        self.assertEqual(min_dist, expected_min_dist)
