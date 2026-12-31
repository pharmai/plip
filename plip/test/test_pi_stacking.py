import math
import unittest

from plip.test.helpers import pdb_path

from plip.basic import config
from plip.structure.preparation import PDBComplex, PLInteraction


def characterize_complex(pdb_file: str, binding_site_id: str) -> PLInteraction:
    pdb_complex = PDBComplex()
    pdb_complex.load_pdb(pdb_file)
    for ligand in pdb_complex.ligands:
        if ':'.join([ligand.hetid, ligand.chain, str(ligand.position)]) == binding_site_id:
            pdb_complex.characterize_complex(ligand)
    return pdb_complex.interaction_sets[binding_site_id]


def stacked_rings(degrees: int) -> str:
    """PDB block with a phenylalanine and a benzene that is its ring, moved by 3.6 Angstrom"""
    cos, sin = math.cos(math.radians(degrees)), math.sin(math.radians(degrees))

    def turn(x: float, y: float, z: float) -> tuple[float, ...]:
        return round(x, 3), round(cos * y - sin * z, 3), round(sin * y + cos * z, 3)

    ring = [turn(1.39 * math.cos(math.radians(60 * i)), 1.39 * math.sin(math.radians(60 * i)), 0.0) for i in range(6)]
    offset = turn(0.8, 0.6, 3.5)
    atoms = [('ATOM', name, 'PHE A   1', xyz) for name, xyz in zip(('CG', 'CD1', 'CE1', 'CZ', 'CE2', 'CD2'), ring)]
    atoms += [('ATOM', name, 'PHE A   1', turn(*xyz)) for name, xyz in (
        ('CB', (2.9, 0.0, 0.0)), ('CA', (3.4, 1.2, 0.75)), ('N', (4.85, 1.2, 0.75)),
        ('C', (2.9, 2.45, 0.1)), ('O', (2.2, 3.25, 0.75)))]
    atoms += [('HETATM', f'C{i + 1}', 'BNZ B   1', tuple(c + o for c, o in zip(xyz, offset)))
              for i, xyz in enumerate(ring)]
    lines = [f'{record:<6}{serial:>5}  {name:<3} {residue}    {x:8.3f}{y:8.3f}{z:8.3f}  1.00  0.00           {name[0]}'
             for serial, (record, name, residue, (x, y, z)) in enumerate(atoms, start=1)]
    return '\n'.join([*lines, 'END', ''])


class RingDetectionTest(unittest.TestCase):

    def test_consistent_ring_detection(self) -> None:
        config.NOHYDRO = True
        angles = set()
        for i in range(0, 10):
            interactions = characterize_complex(pdb_path('4dst_protonated.pdb'), 'GCP:A:202')
            angles.add(interactions.pistacking[0].angle)
        self.assertTrue(len(angles) == 1)
        config.NOHYDRO = False

    def test_exactly_parallel_rings(self) -> None:
        """The angle between the ring planes is 0 here, up to rounding errors in either direction"""
        for degrees in range(0, 90, 5):
            with self.subTest(degrees=degrees):
                pdb_complex = PDBComplex()
                pdb_complex.load_pdb(stacked_rings(degrees), as_string=True)
                pdb_complex.analyze()
                stackings = pdb_complex.interaction_sets['BNZ:B:1'].pistacking
                self.assertEqual([stacking.type for stacking in stackings], ['P'])
